// Copyright 2024-2026 keplertech.io
// SPDX-License-Identifier: Apache-2.0

#include "property/SvaPropertyTranslator.h"

#include <algorithm>
#include <cstdint>
#include <map>
#include <optional>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

#include "NLDB0.h"
#include "SNLDesign.h"
#include "SNLInstance.h"
#include "SNLRTLInfos.h"
#include "SNLSVConstructor.h"
#include "property/BoolExprOps.h"

#include "slang/ast/ASTContext.h"
#include "slang/ast/ASTVisitor.h"
#include "slang/ast/Compilation.h"
#include "slang/ast/EvalContext.h"
#include "slang/ast/Expression.h"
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
#include "slang/ast/symbols/MemberSymbols.h"
#include "slang/ast/symbols/SubroutineSymbols.h"
#include "slang/ast/symbols/VariableSymbols.h"
#include "slang/ast/types/Type.h"
#include "slang/numeric/ConstantValue.h"
#include "slang/numeric/SVInt.h"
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

// A packed value in the current step, least significant bit first.
using Bits = std::vector<BoolExpr*>;

struct Unsupported {
  std::string reason;
};

// A property that reads the ticks of another clock than its own, in a model
// whose steps are the cycles of one clock.
struct NeedsSeveralClocks {};

// Bounds that keep one property from allocating an unreasonable amount of
// logic or history.
constexpr size_t kMaxWidth = 4096;
constexpr int64_t kMaxPastTicks = 4096;
// A multiplier or a divider grows with the square of its width.
constexpr size_t kMaxArithmeticWidth = 64;
// Bounds on a function called from a property: calls inside calls, and the
// turns of one loop.
constexpr size_t kMaxCallDepth = 16;
constexpr size_t kMaxLoopTurns = 4096;

BoolExpr* orReduce(const Bits& bits) {
  BoolExpr* result = constFalse();
  for (auto* bit : bits) {
    result = orExpr(result, bit);
  }
  return result;
}

BoolExpr* andReduce(const Bits& bits) {
  BoolExpr* result = constTrue();
  for (auto* bit : bits) {
    result = andExpr(result, bit);
  }
  return result;
}

BoolExpr* xorReduce(const Bits& bits) {
  BoolExpr* result = constFalse();
  for (auto* bit : bits) {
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

// Truncates, or extends with the sign bit or with zeros.
Bits resize(Bits bits, size_t width, bool signExtend) {
  BoolExpr* fill = signExtend && !bits.empty() ? bits.back() : constFalse();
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
    bit = notExpr(bit);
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

// The low bits of a * b, by shift and add. They are the same for signed and
// for unsigned operands of that width.
Bits multiplyBits(const Bits& a, const Bits& b) {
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

// Quotient or remainder of a / b for a divisor that is not zero. The division
// truncates toward zero and the remainder takes the sign of the dividend, as
// SystemVerilog defines them.
Bits divideBits(Bits a, Bits b, bool isSigned, bool remainder) {
  BoolExpr* negativeA = isSigned ? a.back() : constFalse();
  BoolExpr* negativeB = isSigned ? b.back() : constFalse();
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

// True when the value of `expr`, extended afterwards, is what evaluating it
// at a greater width gives: no operator in it wraps at its own width.
bool keepsValueWhenWidened(const Expression& expr) {
  switch (expr.kind) {
    case ExpressionKind::NamedValue:
    case ExpressionKind::IntegerLiteral:
    case ExpressionKind::ElementSelect:
    case ExpressionKind::RangeSelect:
    case ExpressionKind::MemberAccess:
    case ExpressionKind::Concatenation:
    case ExpressionKind::Replication:
    case ExpressionKind::Call:
      return true;
    default:
      return false;
  }
}

Bits shiftBy(const Bits& value, size_t distance, bool left, BoolExpr* fill) {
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
        unknown_(request.unknown),
        endpoint_(request.endpoint),
        tick_(request.tick),
        align_(request.align),
        future_(request.future) {}

  // From here on the operands are those of the property itself, sampled at
  // the ticks of its clocking event: the steps where `gate` holds.
  void enterBody(const slang::ast::SignalEventControl* event, BoolExpr* gate) {
    event_ = event;
    gate_ = gate;
  }

  bool readsHistory() const { return !previousByBit_.empty(); }

  Bits compile(const Expression& expr) {
    if (expr.kind == ExpressionKind::MinTypMax) {
      return compile(expr.as<slang::ast::MinTypMaxExpression>().selected());
    }
    if (!expr.type->isIntegral()) {
      throw Unsupported{"an operand that is not a packed value"};
    }
    const size_t width = expr.type->getBitWidth();
    if (width == 0 || width > kMaxWidth) {
      throw Unsupported{"an operand of unsupported width"};
    }
    if (const auto value = constant(expr)) {
      return fromConstant(*value, width);
    }
    Bits bits = compileNonConstant(expr, width);
    if (bits.size() != width) {
      throw Unsupported{"an operand whose width could not be resolved"};  // LCOV_EXCL_LINE
    }
    return bits;
  }

  // A Boolean operand is true when its value is not zero.
  BoolExpr* truth(const Expression& expr) { return orReduce(compile(expr)); }

  // a == b with both operands brought to `width` bits, extended by their sign
  // only when `isSigned`.
  BoolExpr* equalAt(const Expression& a, const Expression& b, size_t width,
                    bool isSigned) {
    return equalBits(resize(compile(a), width, isSigned),
                     resize(compile(b), width, isSigned));
  }

 private:
  // The value of an expression that does not depend on any signal.
  std::optional<slang::SVInt> constant(const Expression& expr) const {
    slang::ast::EvalContext context(astContext_);
    const auto value = expr.eval(context);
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

  static Bits fromConstant(const slang::SVInt& value, size_t width) {
    if (value.hasUnknown()) {
      throw Unsupported{"a constant with unknown bits"};
    }
    Bits bits;
    bits.reserve(width);
    const size_t valueWidth = value.getBitWidth();
    for (size_t i = 0; i < width && i < valueWidth; ++i) {
      bits.push_back(value[static_cast<int32_t>(i)].value == 1 ? constTrue()
                                                               : constFalse());
    }
    return resize(std::move(bits), width, value.isSigned());
  }

  Bits compileNonConstant(const Expression& expr, size_t width) {
    // An element or a member of an unpacked value comes ready from the
    // frontend, which knows how the value is laid out.
    if (const auto* name = link_.getOperandBinding(expr)) {
      const auto bound = signals_.find(*name);
      if (bound == signals_.end() || bound->second.size() != width) {
        throw Unsupported{"operand `" + *name + "` is not bound by the frontend"};  // LCOV_EXCL_LINE
      }
      return bound->second;
    }
    switch (expr.kind) {
      case ExpressionKind::NamedValue:
      case ExpressionKind::HierarchicalValue:
        return signal(expr, width);
      case ExpressionKind::Conversion: {
        const auto& conversion = expr.as<slang::ast::ConversionExpression>();
        const auto& operand = conversion.operand();
        if (!operand.type->isIntegral()) {
          throw Unsupported{"a conversion from a value that is not packed"};
        }
        // A propagated conversion extends by the sign of the type it
        // propagates; every other conversion by the sign of its operand.
        const bool signExtend =
            conversion.conversionKind == slang::ast::ConversionKind::Propagated
                ? expr.type->isSigned()
                : operand.type->isSigned();
        return resize(compile(operand), width, signExtend);
      }
      case ExpressionKind::UnaryOp:
        return unary(expr.as<slang::ast::UnaryExpression>(), width);
      case ExpressionKind::BinaryOp:
        return binary(expr.as<slang::ast::BinaryExpression>(), width);
      case ExpressionKind::ConditionalOp: {
        const auto& conditional = expr.as<slang::ast::ConditionalExpression>();
        if (conditional.conditions.size() != 1 ||
            conditional.conditions.front().pattern != nullptr) {
          throw Unsupported{"a conditional operator with a pattern"};
        }
        BoolExpr* select = truth(*conditional.conditions.front().expr);
        const Bits whenTrue = compile(conditional.left());
        const Bits whenFalse = compile(conditional.right());
        Bits result(width);
        for (size_t i = 0; i < width; ++i) {
          result[i] = muxBit(select, whenTrue[i], whenFalse[i]);
        }
        return result;
      }
      case ExpressionKind::Inside:
        return resize({inside(expr.as<slang::ast::InsideExpression>())}, width,
                      false);
      case ExpressionKind::Concatenation: {
        // Operands are written most significant first.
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
        if (access.member.kind != SymbolKind::Field ||
            !access.value().type->isIntegral()) {
          throw Unsupported{"a member access outside a packed structure"};
        }
        const Bits value = compile(access.value());
        const auto offset = static_cast<size_t>(
            access.member.as<slang::ast::FieldSymbol>().bitOffset);
        if (offset + width > value.size()) {
          throw Unsupported{"a member access outside its structure"};  // LCOV_EXCL_LINE
        }
        return Bits(value.begin() + offset, value.begin() + offset + width);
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

  Bits signal(const Expression& expr, size_t width) const {
    const auto& symbol = expr.as<slang::ast::ValueExpressionBase>().symbol;
    if (!calls_.empty()) {
      // An argument or a variable of the function being run.
      const auto& values = calls_.back()->values;
      if (const auto local = values.find(&symbol); local != values.end()) {
        if (local->second.size() != width ||
            std::find(local->second.begin(), local->second.end(), nullptr) !=
                local->second.end()) {
          throw Unsupported{"function variable `" + std::string(symbol.name) +
                            "` read before it is set"};
        }
        return local->second;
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
      throw Unsupported{"signal `" + name + "` is not bound by the frontend"};
    }
    return found->second;
  }

  Bits unary(const slang::ast::UnaryExpression& expr, size_t width) {
    const Bits operand = compile(expr.operand());
    switch (expr.op) {
      case UnaryOperator::Plus:
        return operand;
      case UnaryOperator::Minus:
        return addBits(invert(operand), Bits(operand.size(), constFalse()),
                       constTrue());
      case UnaryOperator::BitwiseNot:
        return invert(operand);
      case UnaryOperator::LogicalNot:
        return resize({notExpr(orReduce(operand))}, width, false);
      case UnaryOperator::BitwiseAnd:
        return resize({andReduce(operand)}, width, false);
      case UnaryOperator::BitwiseNand:
        return resize({notExpr(andReduce(operand))}, width, false);
      case UnaryOperator::BitwiseOr:
        return resize({orReduce(operand)}, width, false);
      case UnaryOperator::BitwiseNor:
        return resize({notExpr(orReduce(operand))}, width, false);
      case UnaryOperator::BitwiseXor:
        return resize({xorReduce(operand)}, width, false);
      case UnaryOperator::BitwiseXnor:
        return resize({notExpr(xorReduce(operand))}, width, false);
      default:
        throw Unsupported{"an increment or decrement operator"};
    }
  }

  Bits binary(const slang::ast::BinaryExpression& expr, size_t width) {
    const auto bit = [&](BoolExpr* value) { return resize({value}, width, false); };
    switch (expr.op) {
      case BinaryOperator::LogicalAnd:
        return bit(andExpr(truth(expr.left()), truth(expr.right())));
      case BinaryOperator::LogicalOr:
        return bit(orExpr(truth(expr.left()), truth(expr.right())));
      case BinaryOperator::LogicalImplication:
        return bit(orExpr(notExpr(truth(expr.left())), truth(expr.right())));
      case BinaryOperator::LogicalEquivalence:
        return bit(notExpr(xorExpr(truth(expr.left()), truth(expr.right()))));
      case BinaryOperator::LogicalShiftLeft:
      case BinaryOperator::ArithmeticShiftLeft:
        return shift(expr, true, constFalse());
      case BinaryOperator::LogicalShiftRight:
        return shift(expr, false, constFalse());
      case BinaryOperator::ArithmeticShiftRight: {
        const Bits value = compile(expr.left());
        return shift(expr, false,
                     expr.type->isSigned() ? value.back() : constFalse());
      }
      case BinaryOperator::Power:
        return power(expr, width);
      case BinaryOperator::WildcardEquality:
      case BinaryOperator::WildcardInequality:
        // An unknown bit of a constant right side matches anything. Without
        // one the comparison is the plain one below.
        if (const auto pattern = constant(expr.right());
            pattern && pattern->hasUnknown()) {
          BoolExpr* matched = matchesPattern(compile(expr.left()), *pattern);
          return bit(expr.op == BinaryOperator::WildcardEquality
                         ? matched
                         : notExpr(matched));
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
      case BinaryOperator::Add:
        return resize(addBits(left, right, constFalse()), width, isSigned);
      case BinaryOperator::Subtract:
        return resize(addBits(left, invert(right), constTrue()), width, isSigned);
      case BinaryOperator::BinaryAnd:
      case BinaryOperator::BinaryOr:
      case BinaryOperator::BinaryXor:
      case BinaryOperator::BinaryXnor: {
        Bits result(common);
        for (size_t i = 0; i < common; ++i) {
          switch (expr.op) {
            case BinaryOperator::BinaryAnd:
              result[i] = andExpr(left[i], right[i]);
              break;
            case BinaryOperator::BinaryOr:
              result[i] = orExpr(left[i], right[i]);
              break;
            case BinaryOperator::BinaryXor:
              result[i] = xorExpr(left[i], right[i]);
              break;
            default:
              result[i] = notExpr(xorExpr(left[i], right[i]));
              break;
          }
        }
        return resize(std::move(result), width, isSigned);
      }
      // Values are two-valued, so case equality is plain equality.
      case BinaryOperator::Equality:
      case BinaryOperator::CaseEquality:
      case BinaryOperator::WildcardEquality:
        return bit(equalBits(left, right));
      case BinaryOperator::Inequality:
      case BinaryOperator::CaseInequality:
      case BinaryOperator::WildcardInequality:
        return bit(notExpr(equalBits(left, right)));
      case BinaryOperator::LessThan:
        return bit(lessThan(left, right, isSigned));
      case BinaryOperator::GreaterThan:
        return bit(lessThan(right, left, isSigned));
      case BinaryOperator::LessThanEqual:
        return bit(notExpr(lessThan(right, left, isSigned)));
      case BinaryOperator::GreaterThanEqual:
        return bit(notExpr(lessThan(left, right, isSigned)));
      case BinaryOperator::Multiply:
      case BinaryOperator::Divide:
      case BinaryOperator::Mod: {
        if (common > kMaxArithmeticWidth) {
          throw Unsupported{"a multiplication, division or modulo wider than " +
                            std::to_string(kMaxArithmeticWidth) + " bits"};
        }
        if (expr.op == BinaryOperator::Multiply) {
          return resize(multiplyBits(left, right), width, isSigned);
        }
        // A division by zero has no known result, so the divisor must be a
        // constant that is not zero.
        const bool constantDivisor =
            std::all_of(right.begin(), right.end(), [](BoolExpr* value) {
              return value == constTrue() || value == constFalse();
            });
        if (!constantDivisor || orReduce(right) == constFalse()) {
          throw Unsupported{"division or modulo by a value that is not a "
                            "nonzero constant"};
        }
        return resize(divideBits(std::move(left), std::move(right), isSigned,
                                 expr.op == BinaryOperator::Mod),
                      width, isSigned);
      }
      default:
        throw Unsupported{"a binary operator that is not supported yet"};  // LCOV_EXCL_LINE
    }
  }

  // base ** exponent for a constant exponent that is not negative: repeated
  // multiplication at the width of the base, which is the width of the
  // result. Any other exponent needs the rules for a negative power and for a
  // result without a value.
  Bits power(const slang::ast::BinaryExpression& expr, size_t width) {
    const auto exponent = constantInt(expr.right());
    if (!exponent || *exponent < 0) {
      throw Unsupported{"the power operator with an exponent that is not a "
                        "constant, or is negative"};
    }
    if (width > kMaxArithmeticWidth) {
      throw Unsupported{"a power wider than " +
                        std::to_string(kMaxArithmeticWidth) + " bits"};
    }
    Bits square = resize(compile(expr.left()), width, expr.type->isSigned());
    Bits result(width, constFalse());
    result.front() = constTrue();
    for (auto rest = static_cast<uint64_t>(*exponent); rest != 0; rest >>= 1) {
      if ((rest & 1) != 0) {
        result = multiplyBits(result, square);
      }
      if (rest != 1) {
        square = multiplyBits(square, square);
      }
    }
    return result;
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
        result = andExpr(result, bit.value == 1 ? value[i] : notExpr(value[i]));
      }
    }
    return result;
  }

  Bits shift(const slang::ast::BinaryExpression& expr, bool left, BoolExpr* fill) {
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
    // set, or shifts everything out once 2^k reaches the width.
    const Bits amount = compile(expr.right());
    for (size_t stage = 0; stage < amount.size(); ++stage) {
      const bool beyond = stage >= 63 || (uint64_t{1} << stage) >= value.size();
      const Bits shifted =
          beyond ? Bits(value.size(), fill)
                 : shiftBy(value, size_t{1} << stage, left, fill);
      for (size_t i = 0; i < value.size(); ++i) {
        value[i] = muxBit(amount[stage], shifted[i], value[i]);
      }
    }
    return value;
  }

  BoolExpr* inside(const slang::ast::InsideExpression& expr) {
    const bool leftSigned = expr.left().type->isSigned();
    const Bits left = compile(expr.left());
    // Each comparison is made at the common width of its two operands, signed
    // only when both are.
    struct Pair {
      Bits value;
      Bits other;
      bool isSigned;
    };
    const auto widen = [&](const Expression& other) {
      const Bits bits = compile(other);
      const size_t common = std::max(left.size(), bits.size());
      const bool isSigned = leftSigned && other.type->isSigned();
      return Pair{resize(left, common, isSigned), resize(bits, common, isSigned),
                  isSigned};
    };
    BoolExpr* result = constFalse();
    for (const auto* item : expr.rangeList()) {
      if (item->kind != ExpressionKind::ValueRange) {
        // A set value is compared as by ==?.
        if (const auto pattern = constant(*item);
            pattern && pattern->hasUnknown()) {
          result = orExpr(result, matchesPattern(left, *pattern));
          continue;
        }
        const Pair pair = widen(*item);
        result = orExpr(result, equalBits(pair.value, pair.other));
        continue;
      }
      const auto& range = item->as<slang::ast::ValueRangeExpression>();
      if (range.rangeKind != slang::ast::ValueRangeKind::Simple) {
        throw Unsupported{"a tolerance range"};
      }
      const Pair low = widen(range.left());
      const Pair high = widen(range.right());
      result = orExpr(
          result,
          andExpr(notExpr(lessThan(low.value, low.other, low.isSigned)),
                  notExpr(lessThan(high.other, high.value, high.isSigned))));
    }
    return result;
  }

  // Offset of element `index` of a packed value, in elements from its least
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
    if (!valueType.isIntegral() || !valueType.hasFixedRange()) {
      throw Unsupported{"an element select on a value that is not packed"};
    }
    const Bits value = compile(expr.value());
    const auto range = valueType.getFixedRange();
    const auto element = [&](int64_t index) {
      const auto offset = elementOffset(range, index);
      if (!offset || (*offset + 1) * width > value.size()) {
        throw Unsupported{"an index outside its vector"};
      }
      return Bits(value.begin() + *offset * width,
                  value.begin() + (*offset + 1) * width);
    };
    if (const auto index = fixedInt(expr.selector())) {
      return element(*index);
    }
    const Bits selector = compile(expr.selector());
    const bool selectorSigned = expr.selector().type->isSigned();
    const size_t indexBits = selector.size();
    const bool canLeave =
        indexBits > 30 ||
        (selectorSigned ? -(int64_t{1} << (indexBits - 1)) : 0) < range.lower() ||
        (int64_t{1} << (selectorSigned ? indexBits - 1 : indexBits)) - 1 >
            range.upper();
    Bits result(width, constFalse());
    Bits inside(width, constFalse());
    for (int64_t index = range.lower(); index <= range.upper(); ++index) {
      BoolExpr* selected = equalsConstant(selector, index, selectorSigned);
      if (selected == constFalse()) {
        continue;
      }
      const Bits bits = element(index);
      for (size_t i = 0; i < width; ++i) {
        result[i] = orExpr(result[i], andExpr(selected, bits[i]));
        inside[i] = orExpr(inside[i], selected);
      }
    }
    return canLeave ? unknownOutside(std::move(result), inside, valueType)
                    : result;
  }

  // A bit read outside its vector has no value of the design. In a vector of
  // two-state bits it is 0, as `bits` has it. Otherwise it is unknown, which
  // is any value here: "The Dangers of Living with an X", M. Turpin (2003).
  Bits unknownOutside(Bits bits, const Bits& inside,
                      const slang::ast::Type& vector) {
    for (size_t i = 0; vector.isFourState() && i < bits.size(); ++i) {
      bits[i] = orExpr(bits[i], andExpr(notExpr(inside[i]), unknown_()));
    }
    return bits;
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
      result = andExpr(result, one ? bits[i] : notExpr(bits[i]));
    }
    return result;
  }

  Bits rangeSelect(const slang::ast::RangeSelectExpression& expr, size_t width) {
    const auto& valueType = *expr.value().type;
    if (!valueType.isIntegral() || !valueType.hasFixedRange()) {
      throw Unsupported{"a part select on a value that is not packed"};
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
    // Where the bits selected when the first bound is `start` begin: outside
    // the vector when the select leaves it.
    const auto lowest = [&](int64_t start) {
      int64_t last = *second;
      if (kind == slang::ast::RangeSelectionKind::IndexedUp) {
        last = start + *second - 1;
      } else if (kind == slang::ast::RangeSelectionKind::IndexedDown) {
        last = start - *second + 1;
      }
      const int64_t offset = range.isDescending()
                                 ? std::min(start, last) - range.lower()
                                 : range.upper() - std::max(start, last);
      return offset * static_cast<int64_t>(elementWidth);
    };
    const auto holds = [&](int64_t start) {
      return lowest(start) >= 0 && lowest(start) + width <= value.size();
    };
    if (first) {
      if (!holds(*first)) {
        throw Unsupported{"a part select outside its vector"};
      }
      const auto begin = value.begin() + lowest(*first);
      return Bits(begin, begin + width);
    }
    const Bits base = compile(expr.left());
    const bool baseSigned = expr.left().type->isSigned();
    const auto reached = reach(base, baseSigned);
    const bool canLeave =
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
          result[i] = orExpr(result[i], andExpr(selected, value[position]));
          inside[i] = orExpr(inside[i], selected);
        }
      }
    }
    return canLeave ? unknownOutside(std::move(result), inside, valueType)
                    : result;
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
    if (block == nullptr || block->kind != SymbolKind::ClockingBlock) {
      return clocking;
    }
    return resolved(block->as<slang::ast::ClockingBlockSymbol>().getEvent());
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
      return any;
    }
    if (clocking.kind != slang::ast::TimingControlKind::SignalEvent) {
      throw Unsupported{"a clocking event that is not one posedge or negedge"};
    }
    const auto& event = clocking.as<slang::ast::SignalEventControl>();
    if (!tick_) {
      throw NeedsSeveralClocks{};
    }
    // An edge of a vector is the edge of its least significant bit (IEEE
    // 1800-2017, 9.4.2); any change of a vector is a change of any bit.
    const Bits level = compile(event.expr);
    std::string problem;
    const auto rising = [&](BoolExpr* value, bool& keeps) {
      BoolExpr* ticks = tick_(value, keeps, problem);
      if (ticks == nullptr) {
        throw Unsupported{problem};
      }
      return ticks;
    };
    BoolExpr* ticks = nullptr;
    if (event.edge == slang::ast::EdgeKind::PosEdge) {
      ticks = rising(level.front(), endless);
    } else if (event.edge == slang::ast::EdgeKind::NegEdge) {
      ticks = rising(notExpr(level.front()), endless);
    } else if (event.edge == slang::ast::EdgeKind::BothEdges) {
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
      ticks = andExpr(ticks, truth(*event.iffCondition));
      endless = false;
    }
    return ticks;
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
    bool endless = false;
    return ticksOf(clocking, endless);
  }

  // 1 at a tick of the property clock when `events` was 1 in a step since
  // its tick before, this one included.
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
    const auto arguments = expr.arguments();
    const auto present = [&](size_t index) {
      return index < arguments.size() && arguments[index] != nullptr &&
             arguments[index]->kind != ExpressionKind::EmptyArgument;
    };
    const auto bit = [&](BoolExpr* value) { return resize({value}, width, false); };
    if (!present(0)) {
      throw Unsupported{"`" + name + "` without an argument"};
    }
    const Expression& argument = *arguments[0];
    if (name == "$future_gclk" || name == "$rising_gclk" ||
        name == "$falling_gclk" || name == "$steady_gclk" ||
        name == "$changing_gclk") {
      // The value at the next tick of the global clock (IEEE 1800-2017,
      // 16.9.4), for a property on that clock.
      const auto* block = globalClocking();
      if (block == nullptr || !future_) {
        throw Unsupported{"`" + name + "` without a global clocking"};  // LCOV_EXCL_LINE
      }
      if (!isPropertyClock(block->getEvent())) {
        throw Unsupported{"`" + name + "` in a property that is not on the "
                          "global clock"};
      }
      const Bits now = compile(argument);
      Bits next = now;
      for (auto& value : next) {
        std::string problem;
        value = future_(value, problem);
        if (value == nullptr) {
          throw Unsupported{problem};
        }
      }
      if (name == "$future_gclk") {
        return resize(std::move(next), width, argument.type->isSigned());
      }
      // $rising_gclk and $falling_gclk look at the least significant bit.
      if (name == "$rising_gclk") {
        return bit(andExpr(notExpr(now.front()), next.front()));
      }
      if (name == "$falling_gclk") {
        return bit(andExpr(now.front(), notExpr(next.front())));
      }
      BoolExpr* steady = equalBits(now, next);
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
      // With a gating expression only the ticks where it holds count.
      BoolExpr* enable = present(2) ? truth(*arguments[2]) : constTrue();
      Bits bits = compile(argument);
      for (int64_t tick = 0; tick < ticks; ++tick) {
        for (auto& value : bits) {
          value = own != nullptr ? previousAt(value, andExpr(enable, own))
                                 : previous(value, enable);
        }
      }
      return resize(std::move(bits), width, argument.type->isSigned());
    }
    if (name == "$rose" || name == "$fell" || name == "$stable" ||
        name == "$changed" || global) {
      BoolExpr* own = global       ? globalTicks
                      : present(1) ? argumentTicks(*arguments[1])
                                   : nullptr;
      const auto before = [&](BoolExpr* value) {
        return own != nullptr ? previousAt(value, own) : previous(value);
      };
      const Bits now = compile(argument);
      // $rose and $fell look at the least significant bit only.
      if (name == "$rose" || name == "$rose_gclk") {
        return bit(andExpr(now.front(), notExpr(before(now.front()))));
      }
      if (name == "$fell" || name == "$fell_gclk") {
        return bit(andExpr(notExpr(now.front()), before(now.front())));
      }
      Bits earlier = now;
      for (auto& value : earlier) {
        value = before(value);
      }
      BoolExpr* stable = equalBits(now, earlier);
      return bit(name == "$stable" || name == "$stable_gclk" ? stable
                                                             : notExpr(stable));
    }
    if (name == "$onehot" || name == "$onehot0") {
      BoolExpr* one = constFalse();
      BoolExpr* several = constFalse();
      for (auto* value : compile(argument)) {
        several = orExpr(several, andExpr(one, value));
        one = orExpr(one, value);
      }
      return bit(name == "$onehot" ? andExpr(one, notExpr(several))
                                   : notExpr(several));
    }
    if (name == "$countones") {
      Bits count(width, constFalse());
      for (auto* value : compile(argument)) {
        Bits addend(width, constFalse());
        addend.front() = value;
        count = addBits(count, addend, constFalse());
      }
      return count;
    }
    if (name == "$isunknown") {
      // Values are two-valued: nothing is ever unknown.
      return bit(constFalse());
    }
    // In a concurrent assertion every value is already the sampled one.
    if (name == "$signed" || name == "$unsigned" || name == "$sampled") {
      return resize(compile(argument), width, argument.type->isSigned());
    }
    if (name == "triggered") {
      return bit(endpoint(argument));
    }
    if (name == "matched") {
      // A match that ended since the tick before of the property clock, on
      // the clock of the sequence (IEEE 1800-2017, 16.13.5).
      return bit(sinceLastTick(endpoint(argument)));
    }
    throw Unsupported{"the system function `" + name + "`"};
  }

  BoolExpr* endpoint(const Expression& sequence);

  // Whether `clocking` is the clocking event of the property, written again.
  // A value that is the same at every step: a constant, or inside a function
  // what its statements compute from constants, such as a loop index.
  std::optional<int64_t> fixedInt(const Expression& expr) {
    if (const auto value = constantInt(expr)) {
      return value;
    }
    if (calls_.empty() || !expr.type->isIntegral()) {
      return std::nullopt;
    }
    const Bits bits = compile(expr);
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

  // The values of one function call while its statements run.
  struct Call {
    // Arguments and variables. A bit that no statement has set yet is null.
    std::unordered_map<const slang::ast::Symbol*, Bits> values;
    // What the return statements gave, and the paths that have returned.
    Bits result;
    BoolExpr* returned = constFalse();
  };

  static size_t variableWidth(const slang::ast::ValueSymbol& variable) {
    const auto& type = variable.getType();
    if (!type.isIntegral() || type.getBitWidth() == 0 ||
        type.getBitWidth() > kMaxWidth) {
      throw Unsupported{"a function variable that is not a packed value"};
    }
    return type.getBitWidth();
  }

  // The value of a function for these arguments. Its statements run in order
  // on values that are logic over the signals: a branch on a signal runs both
  // sides, each on its own copy of the values, and keeps bit by bit the side
  // that is taken. A branch or a loop that only depends on constants runs as
  // written.
  Bits callFunction(const slang::ast::CallExpression& expr, size_t width) {
    const std::string name(expr.getSubroutineName());
    const auto* function =
        expr.subroutine.index() == 0 ? std::get<0>(expr.subroutine) : nullptr;
    if (function == nullptr ||
        function->subroutineKind != slang::ast::SubroutineKind::Function ||
        function->returnValVar == nullptr || calls_.size() >= kMaxCallDepth) {
      throw Unsupported{"a call to `" + name + "`"};
    }
    Call call;
    const auto formals = function->getArguments();
    const auto actuals = expr.arguments();
    for (size_t i = 0; i < formals.size(); ++i) {
      if (i >= actuals.size() ||
          formals[i]->direction != slang::ast::ArgumentDirection::In) {
        throw Unsupported{"function `" + name +
                          "` with an argument that is not an input"};
      }
      // The arguments are values of the caller.
      call.values[formals[i]] =
          resize(compile(*actuals[i]), variableWidth(*formals[i]),
                 actuals[i]->type->isSigned());
    }
    call.values[function->returnValVar] =
        Bits(variableWidth(*function->returnValVar), nullptr);
    calls_.push_back(&call);
    try {
      run(function->getBody());
    } catch (...) {
      calls_.pop_back();
      throw;
    }
    calls_.pop_back();
    // A path that did not return gives what was assigned to the function name.
    Bits result = call.values[function->returnValVar];
    for (size_t i = 0; i < result.size(); ++i) {
      BoolExpr* given = i < call.result.size() ? call.result[i] : nullptr;
      if (call.returned == constTrue()) {
        result[i] = given;
      } else if (call.returned != constFalse()) {
        result[i] = given != nullptr && result[i] != nullptr
                        ? muxBit(call.returned, given, result[i])
                        : nullptr;
      }
      if (result[i] == nullptr) {
        throw Unsupported{"function `" + name + "` can end without a value"};
      }
    }
    return resize(std::move(result), width, function->getReturnType().isSigned());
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
    Call yes = *outer;
    Call no = *outer;
    const auto side = [&](Call& values, const std::function<void()>& statements) {
      calls_.back() = &values;
      try {
        statements();
      } catch (...) {
        calls_.back() = outer;
        throw;
      }
      calls_.back() = outer;
    };
    side(yes, whenTrue);
    side(no, whenFalse);
    // A variable set on one side only is not set after the branch, unless
    // the other side has returned and so never reads it again.
    for (auto& [symbol, bits] : outer->values) {
      const Bits& a = yes.values[symbol];
      const Bits& b = no.values[symbol];
      for (size_t i = 0; i < bits.size(); ++i) {
        BoolExpr* x = yes.returned == constTrue() ? b[i] : a[i];
        BoolExpr* y = no.returned == constTrue() ? a[i] : b[i];
        bits[i] = x != nullptr && y != nullptr ? muxBit(condition, x, y) : nullptr;
      }
    }
    Bits result(std::max(yes.result.size(), no.result.size()), nullptr);
    for (size_t i = 0; i < result.size(); ++i) {
      BoolExpr* x = i < yes.result.size() ? yes.result[i] : nullptr;
      BoolExpr* y = i < no.result.size() ? no.result[i] : nullptr;
      result[i] = x != nullptr && y != nullptr ? muxBit(condition, x, y)
                                               : x != nullptr ? x : y;
    }
    outer->result = std::move(result);
    outer->returned = muxBit(condition, yes.returned, no.returned);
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
      const Bits value = compile(*expression);
      const size_t width = std::max(selector.size(), value.size());
      match = orExpr(match,
                     equalBits(resize(selector, width, choice.expr.type->isSigned()),
                               resize(value, width, expression->type->isSigned())));
    }
    choose(match, [&] { run(*item.stmt); },
           [&] { caseFrom(choice, selector, index + 1); });
  }

  void run(const slang::ast::Statement& statement) {
    using slang::ast::StatementKind;
    Call& call = *calls_.back();
    if (call.returned == constTrue()) {
      return;
    }
    switch (statement.kind) {
      case StatementKind::Empty:
        return;
      case StatementKind::List:
        for (const auto* item : statement.as<slang::ast::StatementList>().list) {
          run(*item);
        }
        return;
      case StatementKind::Block:
        return run(statement.as<slang::ast::BlockStatement>().body);
      case StatementKind::VariableDeclaration:
        return declare(statement.as<slang::ast::VariableDeclStatement>().symbol);
      case StatementKind::ExpressionStatement:
        return effect(statement.as<slang::ast::ExpressionStatement>().expr);
      case StatementKind::Conditional: {
        const auto& conditional = statement.as<slang::ast::ConditionalStatement>();
        if (conditional.conditions.size() != 1 ||
            conditional.conditions.front().pattern != nullptr) {
          throw Unsupported{"a conditional statement with a pattern"};
        }
        return choose(truth(*conditional.conditions.front().expr),
                      [&] { run(conditional.ifTrue); },
                      [&] {
                        if (conditional.ifFalse != nullptr) {
                          run(*conditional.ifFalse);
                        }
                      });
      }
      case StatementKind::Case: {
        const auto& choice = statement.as<slang::ast::CaseStatement>();
        if (choice.condition != slang::ast::CaseStatementCondition::Normal) {
          throw Unsupported{"a case statement with wildcards in a function"};
        }
        return caseFrom(choice, compile(choice.expr), 0);
      }
      case StatementKind::ForLoop: {
        const auto& loop = statement.as<slang::ast::ForLoopStatement>();
        for (const auto* variable : loop.loopVars) {
          declare(*variable);
        }
        for (const auto* initializer : loop.initializers) {
          effect(*initializer);
        }
        for (size_t turn = 0; call.returned != constTrue(); ++turn) {
          BoolExpr* more =
              loop.stopExpr != nullptr ? truth(*loop.stopExpr) : constTrue();
          if (more == constFalse()) {
            break;
          }
          if (more != constTrue() || turn >= kMaxLoopTurns) {
            throw Unsupported{"a loop whose end depends on a signal"};
          }
          run(loop.body);
          for (const auto* step : loop.steps) {
            effect(*step);
          }
        }
        return;
      }
      case StatementKind::Return: {
        const auto* value = statement.as<slang::ast::ReturnStatement>().expr;
        if (value == nullptr) {
          throw Unsupported{"a return without a value"};
        }
        // The paths that returned earlier keep what they returned.
        Bits bits = compile(*value);
        for (size_t i = 0; i < bits.size() && i < call.result.size(); ++i) {
          bits[i] = muxBit(call.returned, call.result[i], bits[i]);
        }
        call.result = std::move(bits);
        call.returned = constTrue();
        return;
      }
      default:
        throw Unsupported{"a function statement that is not supported yet"};
    }
  }

  void declare(const slang::ast::ValueSymbol& variable) {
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
            ? resize(compile(*initializer), width, initializer->type->isSigned())
            : Bits(width, nullptr);
  }

  // An expression used as a statement: an assignment, a step of a variable,
  // or a system task, which prints or stops a simulation and computes nothing.
  void effect(const Expression& expr) {
    if (expr.kind == ExpressionKind::Conversion) {
      return effect(expr.as<slang::ast::ConversionExpression>().operand());
    }
    if (expr.kind == ExpressionKind::Call &&
        expr.as<slang::ast::CallExpression>().isSystemCall()) {
      return;
    }
    if (expr.kind == ExpressionKind::Assignment) {
      const auto& assignment = expr.as<slang::ast::AssignmentExpression>();
      if (assignment.isNonBlocking() || assignment.timingControl != nullptr ||
          !assignment.left().type->isIntegral()) {
        throw Unsupported{"a function statement that is not supported yet"};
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
                   resize(std::move(value), assignment.left().type->getBitWidth(),
                          assignment.right().type->isSigned()));
    }
    if (expr.kind == ExpressionKind::UnaryOp) {
      const auto& step = expr.as<slang::ast::UnaryExpression>();
      const bool up = step.op == UnaryOperator::Preincrement ||
                      step.op == UnaryOperator::Postincrement;
      if (up || step.op == UnaryOperator::Predecrement ||
          step.op == UnaryOperator::Postdecrement) {
        const Bits old = compile(step.operand());
        Bits one(old.size(), constFalse());
        one[0] = constTrue();
        return store(step.operand(), up ? addBits(old, one, constFalse())
                                        : addBits(old, invert(one), constTrue()));
      }
    }
    throw Unsupported{"a function statement that is not supported yet"};
  }

  // Writes a variable of the function: all of it, or a part whose place is
  // the same at every step.
  void store(const Expression& target, const Bits& value) {
    size_t offset = 0;
    const Expression* root = &target;
    for (;;) {
      if (root->kind == ExpressionKind::ElementSelect) {
        const auto& select = root->as<slang::ast::ElementSelectExpression>();
        const auto& type = *select.value().type;
        const auto index = fixedInt(select.selector());
        const auto element = type.isIntegral() && type.hasFixedRange() && index
                                 ? elementOffset(type.getFixedRange(), *index)
                                 : std::nullopt;
        if (!element) {
          throw Unsupported{"a write to an element that a signal chooses"};
        }
        offset += *element * select.type->getBitWidth();
        root = &select.value();
      } else if (root->kind == ExpressionKind::RangeSelect) {
        const auto& select = root->as<slang::ast::RangeSelectExpression>();
        const auto& type = *select.value().type;
        const auto first = fixedInt(select.left());
        const auto second = fixedInt(select.right());
        if (!type.isIntegral() || !type.hasFixedRange() || !first || !second) {
          throw Unsupported{"a write to a part that a signal chooses"};
        }
        int64_t last = *second;
        if (select.getSelectionKind() == slang::ast::RangeSelectionKind::IndexedUp) {
          last = *first + *second - 1;
        } else if (select.getSelectionKind() ==
                   slang::ast::RangeSelectionKind::IndexedDown) {
          last = *first - *second + 1;
        }
        const auto range = type.getFixedRange();
        const auto a = elementOffset(range, *first);
        const auto b = elementOffset(range, last);
        if (!a || !b) {
          throw Unsupported{"a part select outside its vector"};
        }
        offset += std::min(*a, *b) * (type.getBitWidth() / range.width());
        root = &select.value();
      } else if (root->kind == ExpressionKind::MemberAccess &&
                 root->as<slang::ast::MemberAccessExpression>().member.kind ==
                     SymbolKind::Field &&
                 root->as<slang::ast::MemberAccessExpression>().value().type->isIntegral()) {
        const auto& access = root->as<slang::ast::MemberAccessExpression>();
        offset += static_cast<size_t>(
            access.member.as<slang::ast::FieldSymbol>().bitOffset);
        root = &access.value();
      } else {
        break;
      }
    }
    auto& values = calls_.back()->values;
    const auto variable =
        root->kind == ExpressionKind::NamedValue
            ? values.find(&root->as<slang::ast::NamedValueExpression>().symbol)
            : values.end();
    if (variable == values.end() || offset + value.size() > variable->second.size()) {
      throw Unsupported{"a function that writes outside its own variables"};
    }
    std::copy(value.begin(), value.end(), variable->second.begin() + offset);
  }

 public:
  bool isPropertyClock(const slang::ast::TimingControl& given) {
    const auto& clocking = resolved(given);
    if (event_ == nullptr ||
        clocking.kind != slang::ast::TimingControlKind::SignalEvent) {
      return false;
    }
    const auto& event = clocking.as<slang::ast::SignalEventControl>();
    return event.edge == event_->edge && event.iffCondition == nullptr &&
           event_->iffCondition == nullptr &&
           compile(event.expr) == compile(event_->expr);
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
  const std::function<BoolExpr*(BoolExpr*, BoolExpr*)>& previous_;
  const std::function<BoolExpr*()>& unknown_;
  const std::function<BoolExpr*(const std::string&, const std::vector<BoolExpr*>&,
                                std::string&)>& endpoint_;
  const std::function<BoolExpr*(BoolExpr*, bool&, std::string&)>& tick_;
  const std::function<BoolExpr*(BoolExpr*, BoolExpr*)>& align_;
  const std::function<BoolExpr*(BoolExpr*, std::string&)>& future_;
  std::map<std::pair<BoolExpr*, BoolExpr*>, BoolExpr*> previousByBit_;
  // The clocking event of the property and its gate, once its body is being
  // compiled.
  const slang::ast::SignalEventControl* event_ = nullptr;
  BoolExpr* gate_ = constTrue();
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

// Writes the temporal structure of a property as the prefix expression
// PropertyCompiler reads, compiling each Boolean operand into one leaf.
class Transcriber {
 public:
  explicit Transcriber(ExpressionCompiler& compiler) : compiler_(compiler) {}

  std::vector<BoolExpr*> leaves;

  std::string leaf(const Expression& expr) { return leaf(compiler_.truth(expr)); }

  std::string leaf(BoolExpr* value) {
    const auto found = std::find(leaves.begin(), leaves.end(), value);
    const auto index = static_cast<size_t>(found - leaves.begin());
    if (found == leaves.end()) {
      leaves.push_back(value);
    }
    return "(leaf " + std::to_string(index) + ")";
  }

  std::string transcribe(const AssertionExpr& expr) {
    switch (expr.kind) {
      case AssertionExprKind::Clocking: {
        // Another clocking event inside the property: what it clocks starts
        // at its nearest tick at or after the point where it is reached
        // (IEEE 1800-2017, 16.13).
        const auto& clocked = expr.as<slang::ast::ClockingAssertionExpr>();
        if (compiler_.isPropertyClock(clocked.clocking)) {
          return transcribe(clocked.expr);
        }
        return compiler_.underClock(
            clocked.clocking, [&](BoolExpr* ticks, bool endless) {
              const std::string gate = leaf(ticks);
              return std::string(endless ? "(clock " : "(clock_gated ") +
                     gate + " " + transcribe(clocked.expr) + ")";
            });
      }
      case AssertionExprKind::DisableIff:
        throw Unsupported{"a nested disable iff"};
      case AssertionExprKind::Simple: {
        const auto& simple = expr.as<slang::ast::SimpleAssertionExpr>();
        if (simple.expr.kind != ExpressionKind::AssertionInstance) {
          return wrapRepetition(simple.repetition, leaf(simple.expr));
        }
        // A named sequence or property: slang already substituted the actual
        // arguments, so its body is transcribed in place.
        const auto& instance =
            simple.expr.as<slang::ast::AssertionInstanceExpression>();
        if (instance.isRecursiveProperty) {
          throw Unsupported{"a recursive property"};
        }
        if (!instance.localVars.empty()) {
          throw Unsupported{"local variables in sequences and properties"};
        }
        return wrapRepetition(simple.repetition, transcribe(instance.body));
      }
      case AssertionExprKind::SequenceConcat: {
        std::string result = "(concat";
        for (const auto& element :
             expr.as<slang::ast::SequenceConcatExpr>().elements) {
          const std::string sequence = transcribe(*element.sequence);
          result += " (" + formatRange(element.delay) + " " + sequence + ")";
        }
        return result + ")";
      }
      case AssertionExprKind::SequenceWithMatch: {
        const auto& withMatch = expr.as<slang::ast::SequenceWithMatchExpr>();
        if (!withMatch.matchItems.empty()) {
          throw Unsupported{"local variable assignments in sequences"};
        }
        return wrapRepetition(withMatch.repetition, transcribe(withMatch.expr));
      }
      case AssertionExprKind::Unary: {
        const auto& unary = expr.as<slang::ast::UnaryAssertionExpr>();
        const char* name = "not";
        switch (unary.op) {
          case slang::ast::UnaryAssertionOperator::Not: name = "not"; break;
          case slang::ast::UnaryAssertionOperator::NextTime: name = "nexttime"; break;
          case slang::ast::UnaryAssertionOperator::SNextTime: name = "s_nexttime"; break;
          case slang::ast::UnaryAssertionOperator::Always: name = "always"; break;
          case slang::ast::UnaryAssertionOperator::SAlways: name = "s_always"; break;
          case slang::ast::UnaryAssertionOperator::Eventually: name = "eventually"; break;
          case slang::ast::UnaryAssertionOperator::SEventually: name = "s_eventually"; break;
        }
        std::string result = std::string("(") + name;
        if (unary.range) {
          result += " " + formatRange(*unary.range);
        }
        return result + " " + transcribe(unary.expr) + ")";
      }
      case AssertionExprKind::Binary: {
        const auto& binary = expr.as<slang::ast::BinaryAssertionExpr>();
        const char* name = "and";
        switch (binary.op) {
          case slang::ast::BinaryAssertionOperator::And: name = "and"; break;
          case slang::ast::BinaryAssertionOperator::Or: name = "or"; break;
          case slang::ast::BinaryAssertionOperator::Intersect: name = "intersect"; break;
          case slang::ast::BinaryAssertionOperator::Throughout: name = "throughout"; break;
          case slang::ast::BinaryAssertionOperator::Within: name = "within"; break;
          case slang::ast::BinaryAssertionOperator::Iff: name = "iff"; break;
          case slang::ast::BinaryAssertionOperator::Until: name = "until"; break;
          case slang::ast::BinaryAssertionOperator::SUntil: name = "s_until"; break;
          case slang::ast::BinaryAssertionOperator::UntilWith: name = "until_with"; break;
          case slang::ast::BinaryAssertionOperator::SUntilWith: name = "s_until_with"; break;
          case slang::ast::BinaryAssertionOperator::Implies: name = "property_implies"; break;
          case slang::ast::BinaryAssertionOperator::OverlappedImplication: name = "implies"; break;
          case slang::ast::BinaryAssertionOperator::NonOverlappedImplication: name = "implies_next"; break;
          case slang::ast::BinaryAssertionOperator::OverlappedFollowedBy: name = "followed_by"; break;
          case slang::ast::BinaryAssertionOperator::NonOverlappedFollowedBy: name = "followed_by_next"; break;
        }
        // Leaves are numbered in source order: left before right.
        const std::string left = transcribe(binary.left);
        const std::string right = transcribe(binary.right);
        return std::string("(") + name + " " + left + " " + right + ")";
      }
      case AssertionExprKind::FirstMatch: {
        const auto& firstMatch = expr.as<slang::ast::FirstMatchAssertionExpr>();
        if (!firstMatch.matchItems.empty()) {
          throw Unsupported{"local variable assignments in sequences"};
        }
        return "(first_match " + transcribe(firstMatch.seq) + ")";
      }
      case AssertionExprKind::StrongWeak: {
        const auto& strongWeak = expr.as<slang::ast::StrongWeakAssertionExpr>();
        return std::string(strongWeak.strength ==
                                   slang::ast::StrongWeakAssertionExpr::Strong
                               ? "(strong "
                               : "(weak ") +
               transcribe(strongWeak.expr) + ")";
      }
      case AssertionExprKind::Abort: {
        const auto& abort = expr.as<slang::ast::AbortAssertionExpr>();
        std::string name = abort.isSync ? "sync_" : "";
        name += abort.action == slang::ast::AbortAssertionExpr::Accept
                    ? "accept_on"
                    : "reject_on";
        const std::string condition = leaf(abort.condition);
        return "(" + name + " " + condition + " " + transcribe(abort.expr) + ")";
      }
      case AssertionExprKind::Conditional: {
        const auto& conditional = expr.as<slang::ast::ConditionalAssertionExpr>();
        std::string result = "(if " + leaf(conditional.condition);
        result += " " + transcribe(conditional.ifExpr);
        if (conditional.elseExpr) {
          result += " " + transcribe(*conditional.elseExpr);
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
          width = std::max<size_t>(width, operand->type->getBitWidth());
          isSigned = isSigned && operand->type->isSigned();
        }
        for (const auto* operand : compared) {
          // Each expression was sized on its own. A narrower one is extended
          // here, which is right only for a value no operator has cut.
          if (operand->type->getBitWidth() != width &&
              !keepsValueWhenWidened(*operand)) {
            throw Unsupported{"a case property whose expressions differ in "
                              "width, where the narrower one is not a plain "
                              "value"};
          }
        }
        std::string result;
        for (const auto& group : selection.items) {
          BoolExpr* selected = constFalse();
          for (const auto* item : group.expressions) {
            selected = orExpr(selected, compiler_.equalAt(selection.expr, *item,
                                                          width, isSigned));
          }
          result += "(if " + leaf(selected) + " " + transcribe(*group.body) + " ";
        }
        if (selection.defaultCase != nullptr) {
          result += transcribe(*selection.defaultCase);
        }
        return result + std::string(selection.items.size(), ')');
      }
      case AssertionExprKind::Invalid:
        break;
    }
    throw Unsupported{"an invalid property expression"};  // LCOV_EXCL_LINE
  }

 private:
  ExpressionCompiler& compiler_;
};

// seq.triggered: 1 in a step where a match of the sequence ends, whenever it
// began. The sequence is followed from every tick of the property clock on.
BoolExpr* ExpressionCompiler::endpoint(const Expression& sequence) {
  if (event_ == nullptr) {
    // A clock or a disable condition does not take the clock of the property.
    throw Unsupported{"`triggered` outside the body of the property"};
  }
  if (sequence.kind != ExpressionKind::AssertionInstance) {
    throw Unsupported{"`triggered` on something else than a named sequence"};  // LCOV_EXCL_LINE
  }
  const auto& instance = sequence.as<slang::ast::AssertionInstanceExpression>();
  if (!instance.localVars.empty()) {
    throw Unsupported{"local variables in sequences and properties"};
  }
  const AssertionExpr* body = &instance.body;
  if (body->kind == AssertionExprKind::Clocking) {
    const auto& clocked = body->as<slang::ast::ClockingAssertionExpr>();
    if (!isPropertyClock(clocked.clocking)) {
      // The sequence is followed on its own clock.
      return underClock(clocked.clocking, [&](BoolExpr* ticks, bool endless) {
        Transcriber transcriber(*this);
        const std::string gate = transcriber.leaf(ticks);
        const std::string expression =
            std::string(endless ? "(clock_edge " : "(clock_iff ") + gate + " " +
            transcriber.transcribe(clocked.expr) + ")";
        std::string problem = "no detector is available";
        BoolExpr* value =
            endpoint_ ? endpoint_(expression, transcriber.leaves, problem)
                      : nullptr;
        if (value == nullptr) {
          throw Unsupported{"`triggered` on a sequence that cannot be "
                            "followed: " + problem};
        }
        return value;
      });
    }
    body = &clocked.expr;
  }
  Transcriber transcriber(*this);
  std::string expression = transcriber.transcribe(*body);
  if (gate_ != constTrue()) {
    expression = std::string(tick_ ? "(clock_edge " : "(clock_iff ") +
                 transcriber.leaf(gate_) + " " + expression + ")";
  }
  std::string problem = "no detector is available";
  BoolExpr* value =
      endpoint_ ? endpoint_(expression, transcriber.leaves, problem) : nullptr;
  if (value == nullptr) {
    throw Unsupported{"`triggered` on a sequence that cannot be followed: " +
                      problem};
  }
  return value;
}

// The assertion statement of a module-level assertion item.
const slang::ast::ConcurrentAssertionStatement* findAssertion(
    const slang::ast::Statement& body) {
  const slang::ast::Statement* current = &body;
  for (;;) {
    if (current->kind == slang::ast::StatementKind::Block) {
      current = &current->as<slang::ast::BlockStatement>().body;
    } else if (current->kind == slang::ast::StatementKind::List &&
               current->as<slang::ast::StatementList>().list.size() == 1) {
      current = current->as<slang::ast::StatementList>().list.front();
    } else {
      break;
    }
  }
  return current->kind == slang::ast::StatementKind::ConcurrentAssertion
             ? &current->as<slang::ast::ConcurrentAssertionStatement>()
             : nullptr;
}

// An immediate assertion of a procedural block, with the statements around
// it from the body of the block inwards.
struct ImmediateSite {
  const slang::ast::ImmediateAssertionStatement* assertion = nullptr;
  std::vector<const slang::ast::Statement*> around;
};

struct ImmediateSiteVisitor {
  std::vector<ImmediateSite> sites;
  std::vector<const slang::ast::Statement*> around;

  template <typename T>
  void visit(const T& statement) {
    if constexpr (std::is_same_v<T, slang::ast::Statement>) {
      statement.visit(*this);
    } else {
      if constexpr (std::is_same_v<T, slang::ast::ImmediateAssertionStatement>) {
        sites.push_back({&statement, around});
      }
      if constexpr (requires { statement.visitStmts(*this); }) {
        around.push_back(&statement);
        statement.visitStmts(*this);
        around.pop_back();
      }
    }
  }
};

using Names = std::unordered_set<const slang::ast::Symbol*>;

// The variables and nets that `node` names.
template <typename Node>
void collectNamed(const Node& node, Names& names) {
  node.visit(slang::ast::makeVisitor(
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

// The variables that `statement` assigns: `blocking` gets those of a blocking
// assignment, an increment, a decrement or an argument that a call may write,
// and `nonblocking` those of a nonblocking assignment. A name inside an index
// on the left counts too, which only refuses more.
void collectAssigned(const slang::ast::Statement& statement,
                     Names& blocking,
                     Names& nonblocking) {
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
// itself assigns the variable in between: such an assertion is refused.
void translateImmediate(const slang::ast::ProceduralBlockSymbol& block,
                        const ImmediateSite& site,
                        ExpressionCompiler& compiler,
                        TranslatedProperty& result) {
  using slang::ast::StatementKind;
  using slang::ast::TimingControlKind;
  const auto& body = block.getBody();
  const auto& assertion = *site.assertion;

  // The clock of the block: the one edge of its event control. With more
  // edges, as in `@(posedge clk or negedge rst_n)`, the clock is the one that
  // the block does not read. Without an edge the block has no clock.
  const slang::ast::SignalEventControl* clockEvent = nullptr;
  if (body.kind == StatementKind::Timed) {
    const auto& timed = body.as<slang::ast::TimedStatement>();
    std::vector<const slang::ast::SignalEventControl*> edges;
    const auto addEvent = [&](const slang::ast::TimingControl& control) {
      if (control.kind != TimingControlKind::SignalEvent) {
        throw Unsupported{"an immediate assertion in a block whose event "
                          "control is not a list of signals"};
      }
      const auto& event = control.as<slang::ast::SignalEventControl>();
      if (event.edge == slang::ast::EdgeKind::PosEdge ||
          event.edge == slang::ast::EdgeKind::NegEdge) {
        edges.push_back(&event);
      } else if (event.edge == slang::ast::EdgeKind::None) {
        // Such a block runs when a listed signal changes, not whenever what
        // the assertion reads does.
        throw Unsupported{"an immediate assertion in a block that runs on a "
                          "list of signals without an edge"};
      } else {
        throw Unsupported{"an immediate assertion in a block that runs on both "
                          "edges of a signal"};
      }
    };
    if (timed.timing.kind == TimingControlKind::EventList) {
      for (const auto* event :
           timed.timing.as<slang::ast::EventListControl>().events) {
        addEvent(*event);
      }
    } else if (timed.timing.kind != TimingControlKind::ImplicitEvent) {
      addEvent(timed.timing);
    }
    Names read;
    if (edges.size() > 1) {
      collectNamed(timed.stmt, read);
    }
    for (const auto* edge : edges) {
      Names named;
      collectNamed(edge->expr, named);
      if (std::none_of(named.begin(), named.end(), [&](const auto* name) {
            return read.find(name) != read.end();
          })) {
        if (clockEvent != nullptr) {
          clockEvent = nullptr;
          break;
        }
        clockEvent = edge;
      }
    }
    if (!edges.empty() && clockEvent == nullptr) {
      throw Unsupported{"an immediate assertion in a block whose clock cannot "
                        "be told from its event control"};
    }
  } else if (block.procedureKind == slang::ast::ProceduralBlockKind::Always &&
             !block.isFromAssertion) {
    throw Unsupported{"an immediate assertion in an always block without an "
                      "event control"};
  }

  // reached: the conditions around the assertion select it.
  BoolExpr* reached = constTrue();
  // What the block still runs after the assertion, and what it reads to
  // reach it.
  std::vector<const slang::ast::Statement*> later;
  std::vector<const Expression*> conditions;
  for (size_t i = 0; i < site.around.size(); ++i) {
    const auto* outer = site.around[i];
    const slang::ast::Statement* inner =
        i + 1 < site.around.size() ? site.around[i + 1] : &assertion;
    switch (outer->kind) {
      case StatementKind::Block:
        if (outer->as<slang::ast::BlockStatement>().blockKind !=
            slang::ast::StatementBlockKind::Sequential) {
          throw Unsupported{"an immediate assertion inside a fork"};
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
        const auto& conditional = outer->as<slang::ast::ConditionalStatement>();
        BoolExpr* taken = constTrue();
        for (const auto& condition : conditional.conditions) {
          if (condition.pattern != nullptr) {
            throw Unsupported{"an immediate assertion under a condition with a "
                              "pattern"};
          }
          taken = andExpr(taken, compiler.truth(*condition.expr));
          conditions.push_back(condition.expr);
        }
        reached = andExpr(reached,
                          inner == &conditional.ifTrue ? taken : notExpr(taken));
        break;
      }
      case StatementKind::Case: {
        // The first item that equals the case expression is selected. As in
        // a case property, every expression is compared at the width of the
        // widest one, signed only when all are.
        const auto& selection = outer->as<slang::ast::CaseStatement>();
        if (selection.condition != slang::ast::CaseStatementCondition::Normal) {
          throw Unsupported{"an immediate assertion inside `casez`, `casex` or "
                            "`case inside`"};
        }
        std::vector<const Expression*> compared{&selection.expr};
        for (const auto& group : selection.items) {
          compared.insert(compared.end(), group.expressions.begin(),
                          group.expressions.end());
        }
        size_t width = 0;
        bool isSigned = true;
        for (const auto* operand : compared) {
          width = std::max<size_t>(width, operand->type->getBitWidth());
          isSigned = isSigned && operand->type->isSigned();
        }
        for (const auto* operand : compared) {
          // The expressions of a case statement come with one type.
          if (operand->type->getBitWidth() != width &&
              !keepsValueWhenWidened(*operand)) {
            // LCOV_EXCL_START
            throw Unsupported{"an immediate assertion inside a case statement "
                              "whose expressions differ in width, where the "
                              "narrower one is not a plain value"};
            // LCOV_EXCL_STOP
          }
        }
        conditions.insert(conditions.end(), compared.begin(), compared.end());
        BoolExpr* earlier = constFalse();
        BoolExpr* selected = nullptr;
        for (const auto& group : selection.items) {
          BoolExpr* equal = constFalse();
          for (const auto* item : group.expressions) {
            equal = orExpr(equal, compiler.equalAt(selection.expr, *item, width,
                                                   isSigned));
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
      case StatementKind::ImmediateAssertion:
      case StatementKind::ConcurrentAssertion:
        throw Unsupported{"an immediate assertion inside the action block of "
                          "another assertion"};
      case StatementKind::ForLoop:
      case StatementKind::RepeatLoop:
      case StatementKind::ForeachLoop:
      case StatementKind::WhileLoop:
      case StatementKind::DoWhileLoop:
      case StatementKind::ForeverLoop:
        throw Unsupported{"an immediate assertion inside a loop"};
      default:
        // The event control of the block. The frontend refuses a block with
        // any other statement that holds statements.
        if (outer != &body) {
          // LCOV_EXCL_START
          throw Unsupported{"an immediate assertion inside a statement that is "
                            "not `if`, `case` or a sequential block"};
          // LCOV_EXCL_STOP
        }
        break;
    }
  }
  if (clockEvent != nullptr && clockEvent->iffCondition != nullptr) {
    reached = andExpr(compiler.truth(*clockEvent->iffCondition), reached);
  }
  BoolExpr* holds = compiler.truth(assertion.cond);
  if (compiler.readsHistory()) {
    throw Unsupported{"a sampled value function in an immediate assertion"};
  }

  // A variable the block assigns has, where the assertion reads it, a value
  // of its own: neither the one the wire settles to nor the one the register
  // held. With a clock that is any blocking assignment. Without one it is an
  // assignment that runs after the assertion, or a nonblocking one.
  Names read;
  collectNamed(assertion.cond, read);
  for (const auto* condition : conditions) {
    collectNamed(*condition, read);
  }
  Names blocking;
  Names nonblocking;
  collectAssigned(body, blocking, nonblocking);
  Names after;
  for (const auto* statement : later) {
    collectAssigned(*statement, after, after);
  }
  for (const auto* name : read) {
    const char* how = nullptr;
    if (clockEvent != nullptr) {
      how = blocking.find(name) != blocking.end()
                ? "with a blocking assignment"
                : nullptr;
    } else if (after.find(name) != after.end()) {
      how = "after it";
    } else if (nonblocking.find(name) != nonblocking.end()) {
      how = "with a nonblocking assignment";
    }
    if (how != nullptr) {
      throw Unsupported{"an immediate assertion that reads `" +
                        std::string(name->name) + "`, which its block assigns " +
                        how};
    }
  }

  if (clockEvent != nullptr) {
    const Bits clock = compiler.compile(clockEvent->expr);
    if (clock.size() != 1) {
      throw Unsupported{"a clock that is not a single bit"};  // LCOV_EXCL_LINE
    }
    result.clock = clockEvent->edge == slang::ast::EdgeKind::PosEdge
                       ? clock.front()
                       : notExpr(clock.front());
  }
  result.immediate = true;
  result.disable = constFalse();
  if (reached == constTrue()) {
    result.expression = "(leaf 0)";
    result.leaves = {holds};
  } else {
    result.expression = "(implies (leaf 0) (leaf 1))";
    result.leaves = {reached, holds};
  }
}

TranslatedProperty translate(const PropertyTranslationRequest& request) {
  TranslatedProperty result;
  try {
    const auto* instance = request.instance;
    const auto* link = naja::NL::SNLSVLiveASTLinkRegistry::get(
        instance->getDesign()->getDB());
    const auto* symbol = link != nullptr ? link->getSymbol(instance) : nullptr;
    if (symbol == nullptr || symbol->kind != SymbolKind::ProceduralBlock) {
      throw Unsupported{"the parsed assertion is not available: the design "
                        "must be loaded with keepASTLink"};
    }
    const auto& block = symbol->as<slang::ast::ProceduralBlockSymbol>();
    const auto* assertion = findAssertion(block.getBody());
    const auto* scope = block.getParentScope();
    if (scope == nullptr) {
      throw Unsupported{"no assertion was found for the instance"};  // LCOV_EXCL_LINE
    }

    // Signal names are paths below the module that holds the assertion.
    std::string bodyPrefix;
    for (const auto* outer = scope; outer != nullptr;
         outer = outer->asSymbol().getParentScope()) {
      if (outer->asSymbol().kind == SymbolKind::InstanceBody) {
        bodyPrefix = outer->asSymbol().getHierarchicalPath() + ".";
        break;
      }
    }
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
    ExpressionCompiler compiler(*scope, std::move(bodyPrefix), std::move(signals),
                                *link, request);

    if (assertion == nullptr) {
      // An immediate assertion: the one of the block that stands where the
      // frontend says the instance comes from.
      const auto* sources = scope->getCompilation().getSourceManager();
      const auto place = [](const naja::NL::SNLInstance* property) {
        const auto* infos = property->getRTLInfos();
        return infos != nullptr && infos->hasSourceLoc()
                   ? std::pair(infos->getSourceLoc()->line,
                               infos->getSourceLoc()->column)
                   : std::pair<uint32_t, uint32_t>(0, 0);
      };
      ImmediateSiteVisitor visitor;
      visitor.visit(block.getBody());
      std::vector<const ImmediateSite*> found;
      for (const auto& site : visitor.sites) {
        const auto start = sources->getFullyOriginalLoc(
            sources->getFullyOriginalRange(site.assertion->sourceRange).start());
        if (std::pair<uint32_t, uint32_t>(sources->getLineNumber(start),
                                          sources->getColumnNumber(start)) ==
            place(instance)) {
          found.push_back(&site);
        }
      }
      // The uses of one macro stand at one place. The frontend made their
      // instances in the order of the block, so the instance and its
      // assertion have the same rank among them.
      size_t rank = 0;
      if (found.size() > 1) {
        for (const auto* other : instance->getDesign()->getInstances()) {
          if (other == instance) {
            break;
          }
          if (link->getSymbol(other) == symbol && place(other) == place(instance)) {
            ++rank;
          }
        }
      }
      if (rank >= found.size()) {
        throw Unsupported{"no assertion was found for the instance"};  // LCOV_EXCL_LINE
      }
      translateImmediate(block, *found[rank], compiler, result);
      if (request.tick && result.clock != nullptr) {
        // With several clocks the assertion is checked at the edges of the
        // clock of its block only.
        bool endless = false;
        std::string problem;
        BoolExpr* tick = request.tick(result.clock, endless, problem);
        if (tick == nullptr) {
          throw Unsupported{problem};
        }
        result.expression = std::string(endless ? "(clock_edge (leaf " : "(clock_iff (leaf ") +
                            std::to_string(result.leaves.size()) + ") " +
                            result.expression + ")";
        result.leaves.push_back(tick);
      }
      return result;
    }

    // Peel what only selects the clock and the disable condition, through
    // named properties.
    const AssertionExpr* body = &assertion->propertySpec;
    const slang::ast::TimingControl* clocking = nullptr;
    const Expression* disable = nullptr;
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
          throw Unsupported{"a recursive property"};
        }
        if (!named.localVars.empty()) {
          throw Unsupported{"local variables in sequences and properties"};
        }
        body = &named.body;
      } else {
        break;
      }
    }

    auto& compilation = scope->getCompilation();
    if (clocking == nullptr) {
      if (const auto* inherited = compilation.getDefaultClocking(*scope);
          inherited != nullptr && inherited->kind == SymbolKind::ClockingBlock) {
        clocking =
            &inherited->as<slang::ast::ClockingBlockSymbol>().getEvent();
      }
    }
    if (clocking == nullptr) {
      throw Unsupported{"the property has no clocking event"};
    }
    clocking = &compiler.resolved(*clocking);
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
      const Bits clock = compiler.compile(event->expr);
      // The property advances on the rising edge of this signal.
      result.clock = event->edge == slang::ast::EdgeKind::PosEdge
                         ? clock.front()
                         : notExpr(clock.front());
      // With `iff` the clock ticks only in the steps where the condition
      // holds.
      if (event->iffCondition != nullptr) {
        gate = compiler.truth(*event->iffCondition);
      }
    }

    if (disable == nullptr) {
      disable = compilation.getDefaultDisable(*scope);
    }
    result.disable = disable != nullptr ? compiler.truth(*disable) : constFalse();
    // A past value is the one of the last tick, which neither the condition
    // of the clock nor a disable condition under it can count.
    if ((gate != constTrue() || request.tick) && compiler.readsHistory()) {
      throw Unsupported{"a past value in the iff condition of a clocking event, "
                        "or in a disable condition under one"};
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

    compiler.enterBody(event, gate);
    Transcriber transcriber(compiler);
    result.expression = transcriber.transcribe(*body);
    if (gate != constTrue()) {
      result.expression = std::string(endless ? "(clock_edge " : "(clock_iff ") +
                          transcriber.leaf(gate) + " " + result.expression +
                          ")";
    }
    result.leaves = std::move(transcriber.leaves);
  } catch (const Unsupported& unsupported) {
    result = TranslatedProperty{};
    result.unsupportedReason = unsupported.reason;
  } catch (const NeedsSeveralClocks&) {
    result = TranslatedProperty{};
    result.unsupportedReason = "a property with more than one clocking event";
    result.severalClocks = true;
  }
  return result;
}

}  // namespace

PropertyTranslator makeSvaPropertyTranslator() {
  return translate;
}

}  // namespace KEPLER_FORMAL::SEC
