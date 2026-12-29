// Copyright 2024-2026 keplertech.io
// SPDX-License-Identifier: Apache-2.0

#include "Tree2BoolExpr.h"
#include "BoolExpr.h"
#include "DNL.h"
#include "NLDB0.h"
#include "SNLBusTerm.h"
#include "SNLTruthTable.h"
#include "SNLTruthTableTree.h"
#include <tbb/concurrent_vector.h>
#include <tbb/enumerable_thread_specific.h>
#include <tbb/tbb_allocator.h>
#include <algorithm>
#include <bitset>
#include <cstdint>
#include <mutex>
#include <optional>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

#ifdef DEBUG_PRINTS
#define DEBUG_LOG(fmt, ...) printf(fmt, ##__VA_ARGS__)
#else
#define DEBUG_LOG(fmt, ...)
#endif

using namespace naja::NL;
using namespace KEPLER_FORMAL;

// Global concurrent map from DNL iso IDs to already-created BoolExpr pointers.
// This allows sharing of BoolExpr objects across conversions and threads.
tbb::concurrent_unordered_map<naja::DNL::DNLID, BoolExpr*> Tree2BoolExpr::iso2boolExpr_ =
    tbb::concurrent_unordered_map<naja::DNL::DNLID, BoolExpr*>();

namespace {
// Set by the clause builder for the duration of one build; the maps are filled
// from the conversion threads and drained by takeUnknownReadVars() and
// takeUnknownReadReasons().
std::optional<size_t> unknownReadVarBase;
tbb::concurrent_unordered_map<naja::DNL::DNLID, size_t> unknownReadVars;
tbb::concurrent_unordered_map<naja::DNL::DNLID, std::string> unknownReadReasons;
}  // namespace

void Tree2BoolExpr::setUnknownReadVarBase(std::optional<size_t> base) {
  unknownReadVarBase = base;
  unknownReadVars.clear();
  unknownReadReasons.clear();
}

size_t Tree2BoolExpr::unknownReadVar(naja::DNL::DNLID isoID,
                                     const std::string& what) {
  if (!unknownReadVarBase.has_value() || isoID == naja::DNL::DNLID_MAX) {
    throw std::logic_error(
        "unknown read outside a clause build or on an output without a net: " +
        what);
  }
  const size_t var = *unknownReadVarBase + isoID;
  unknownReadVars.insert({isoID, var});
  unknownReadReasons.insert({isoID, what});
  return var;
}

std::vector<std::pair<naja::DNL::DNLID, size_t>>
Tree2BoolExpr::takeUnknownReadVars() {
  std::vector<std::pair<naja::DNL::DNLID, size_t>> vars(
      unknownReadVars.begin(), unknownReadVars.end());
  std::sort(vars.begin(), vars.end());
  unknownReadVars.clear();
  return vars;
}

std::unordered_map<naja::DNL::DNLID, std::string>
Tree2BoolExpr::takeUnknownReadReasons() {
  std::unordered_map<naja::DNL::DNLID, std::string> reasons(
      unknownReadReasons.begin(), unknownReadReasons.end());
  unknownReadReasons.clear();
  return reasons;
}

// Helper typedefs for thread-local containers. Each pair stores a vector
// allocated with TBB allocator and a size_t representing the logical size.
// These thread-local containers avoid repeated allocations during traversal.

typedef std::vector<BoolExpr*, tbb::tbb_allocator<BoolExpr*>> TermsPair;

// Thread-local storage for DNF terms while building expressions for a node.
thread_local TermsPair termsETS;

TermsPair& getTErmsETS() {
  return termsETS;
}

size_t sizeOfTermsETS() {
  return getTErmsETS().size();
}

void clearTermsETS() {
  auto& termsLocal = getTErmsETS();
  termsLocal.clear();
}

void pushBackTermsETS(BoolExpr* term) {
  getTErmsETS().emplace_back(term);
}

bool emptyTermsETS() {
  return getTErmsETS().empty();
}

// Relevant inputs bitset per node: which child inputs actually affect the table.
// Stored as a vector<uint8_t> (bool-like) with a logical size.
typedef std::pair<std::vector<uint8_t, tbb::tbb_allocator<uint8_t>>, size_t> RelevantPair;

thread_local RelevantPair relevantETS;

RelevantPair& getRelevantETS() {
  return relevantETS;
}

// LCOV_EXCL_START
size_t sizeOfRelevantETS() {  // LCOV_EXCL_LINE
  return getRelevantETS().second;  // LCOV_EXCL_LINE
  // LCOV_EXCL_STOP
}

void clearRelevantETS() {
  auto& relevantLocal = getRelevantETS();
  relevantLocal.first.clear();
}

void setRelevantETS(size_t i, bool b) {
  auto& relevantLocal = getRelevantETS();
  if (i >= relevantLocal.second) {
    // LCOV_EXCL_START
    // LCOV_DISABLED_START
    assert(false && "setRelevantETS: index out of range");
    // LCOV_DISABLED_STOP
    // LCOV_EXCL_STOP
  }
  relevantLocal.first[i] = b;
}

bool getRelevantETS(size_t i) {
  auto& relevantLocal = getRelevantETS();
  if (i >= relevantLocal.second) {
    // LCOV_EXCL_START
    // LCOV_DISABLED_START
    throw std::out_of_range("getRelevantETS: index out of range");
    // LCOV_DISABLED_STOP
    // LCOV_EXCL_STOP
  }
  return relevantLocal.first[i];
// LCOV_EXCL_START
}  // LCOV_EXCL_LINE
// LCOV_EXCL_STOP

// Ensure the relevant vector has at least n entries and initialize them to false.
// The logical size is stored in the second element of the pair.
void reserveRelevantETSwithFalse(size_t n) {
  auto& relevantLocal = getRelevantETS();
  auto& vec = relevantLocal.first;
  auto& sz = relevantLocal.second;
  if (vec.size() >= n) {
    // LCOV_EXCL_START
    vec.assign(n, false);  // LCOV_EXCL_LINE
    sz = n;  // LCOV_EXCL_LINE
    return;  // LCOV_EXCL_LINE
    // LCOV_EXCL_STOP
  }
  size_t oldSize = vec.size();
  vec.resize(n, false);
  vec.assign(n, false);
  sz = n;
}

// Memoization table (thread-local) mapping node IDs to BoolExpr* results.
// The vector is preallocated and indexed by node ID for O(1) lookup.
typedef std::pair<std::vector<BoolExpr*, tbb::tbb_allocator<BoolExpr*>>, size_t> MemoPair;

thread_local MemoPair memoETS;

MemoPair& getMemoETS() {
  return memoETS;
}

void clearMemoETS() {
  auto& memoLocal = getMemoETS();
  memoLocal.first.clear();
}

// Reserve and initialize the memo table to a given logical size.
// The vector elements are set to nullptr to indicate "not computed".
void reserveMemoETS(size_t n) {
  auto& memoLocal = getMemoETS();
  auto& vec = memoLocal.first;
  auto& sz = memoLocal.second;
  if (vec.size() >= n) {
    // LCOV_EXCL_START
    sz = n;  // LCOV_EXCL_LINE
    vec.assign(n, nullptr);  // LCOV_EXCL_LINE
    return;  // LCOV_EXCL_LINE
    // LCOV_EXCL_STOP
  }
  vec.resize(n);
  sz = n;
  vec.assign(n, nullptr);
}

void setMemoETS(size_t i, BoolExpr* expr) {
  auto& memoLocal = getMemoETS();
  assert(i < memoLocal.second && "setMemoETS: index out of range");
  memoLocal.first[i] = expr;
}

BoolExpr* getMemoETS(size_t i) {
  auto& memoLocal = getMemoETS();
  assert(i < memoLocal.second && "getMemoETS: index out of range");
  return memoLocal.first[i];
}

// Temporary storage for child BoolExpr pointers while processing a table node.
typedef std::pair<std::vector<BoolExpr*, tbb::tbb_allocator<BoolExpr*>>, size_t> ChildFETSPair;

thread_local ChildFETSPair childFETS;

ChildFETSPair& getChildFETS() {
  return childFETS;
}

void clearChildFETS() {
  auto& childLocal = getChildFETS();
  childLocal.second = 0;
}

// Reserve child storage and initialize entries to nullptr.
void reserveChildFETS(size_t n) {
  auto& childLocal = getChildFETS();
  auto& vec = childLocal.first;
  auto& sz = childLocal.second;
  if (vec.size() >= n) {
    sz = n;
    vec.assign(n, nullptr);
    return;
  }
  vec.resize(n);
  sz = n;
  vec.assign(n, nullptr);
}

BoolExpr* getChildFETS(size_t i) {
  auto& childLocal = getChildFETS();
  assert(i < childLocal.second && "getChildFETS: index out of range");
  return childLocal.first[i];
}

void setChildFETS(size_t i, BoolExpr* expr) {
  auto& childLocal = getChildFETS();
  assert(i < childLocal.second && "setChildFETS: index out of range");
  childLocal.first[i] = expr;
}

BoolExpr* buildTableSelectTruthTableExprRecursive(
    uint32_t addressSize,
    uint32_t depth,
    uint32_t addressIndex,
    uint64_t prefix) {
  const uint32_t remaining = addressSize - addressIndex;
  if (remaining < 63) {
    if ((prefix << remaining) >= depth) {
      return BoolExpr::createFalse();
    }
  } else if (prefix != 0) {
    return BoolExpr::createFalse();
  }

  if (addressIndex == addressSize) {
    assert(prefix < depth);
    // Dependencies are decoded in flattened model-term order. TABLE_SELECT
    // declares DATA before ADDR, and DATA lane dependencies therefore arrive
    // from the highest row down to row zero.
    return getChildFETS(depth - 1 - static_cast<uint32_t>(prefix));
  }

  BoolExpr* low = buildTableSelectTruthTableExprRecursive(
      addressSize, depth, addressIndex + 1, prefix << 1);
  BoolExpr* high = buildTableSelectTruthTableExprRecursive(
      addressSize, depth, addressIndex + 1, (prefix << 1) | 1);
  if (low == high) {
    return low;
  }

  // The ADDR bits follow all DATA dependencies and arrive MSB first.
  BoolExpr* addressBit = getChildFETS(depth + addressIndex);
  return BoolExpr::Or(
      BoolExpr::And(BoolExpr::Not(addressBit), low),
      BoolExpr::And(addressBit, high));
}

BoolExpr* buildTableSelectTruthTableExpr(const SNLTruthTable& tbl,
                                         uint32_t k) {
  const uint32_t addressSize = tbl.getTableSelectAddressSize();
  const uint32_t depth = tbl.getTableSelectDepth();
  if (k != addressSize + depth) {
    throw std::runtime_error("TABLE_SELECT truth table arity mismatch");
  }
  return buildTableSelectTruthTableExprRecursive(
      addressSize, depth, 0, 0);
}  // LCOV_EXCL_LINE

// A read-only memory is a table select whose rows are constants: the
// dependencies are the address bits, most significant bit first, and the
// metadata column holds this output bit of every row. Rows at or beyond
// depth read 0, like TABLE_SELECT.
BoolExpr* buildRomTruthTableExprRecursive(
    const SNLTruthTable::RomMetadata& rom,
    uint32_t addressIndex,
    uint64_t prefix) {
  const uint32_t remaining = rom.addressSize - addressIndex;
  if ((prefix << remaining) >= rom.depth) {
    return BoolExpr::createFalse();
  }
  if (addressIndex == rom.addressSize) {
    return rom.column[prefix] ? BoolExpr::createTrue()
                              : BoolExpr::createFalse();
  }
  BoolExpr* low = buildRomTruthTableExprRecursive(
      rom, addressIndex + 1, prefix << 1);
  BoolExpr* high = buildRomTruthTableExprRecursive(
      rom, addressIndex + 1, (prefix << 1) | 1);
  if (low == high) {
    return low;
  }
  BoolExpr* addressBit = getChildFETS(addressIndex);
  return BoolExpr::Or(
      BoolExpr::And(BoolExpr::Not(addressBit), low),
      BoolExpr::And(addressBit, high));
}

BoolExpr* buildRomTruthTableExpr(const SNLTruthTable& tbl, uint32_t k) {
  const auto& rom = tbl.getRomMetadata();
  if (k != rom.addressSize) {
    throw std::runtime_error("ROM truth table arity mismatch");
  }
  return buildRomTruthTableExprRecursive(rom, 0, 0);
}

namespace {

using BoolExprBits = std::vector<BoolExpr*>;

struct DivModExprs {
  BoolExprBits quotient;
  BoolExprBits remainder;
};

struct SubtractExprs {
  BoolExprBits difference;
  BoolExpr* borrow = nullptr;
};

std::mutex divModBuildMutex;

BoolExpr* makeIte(
    BoolExpr* condition,
    BoolExpr* whenTrue,
    BoolExpr* whenFalse) {
  if (whenTrue == whenFalse) {
    return whenTrue;
  }
  return BoolExpr::Or(
      BoolExpr::And(condition, whenTrue),
      BoolExpr::And(BoolExpr::Not(condition), whenFalse));
}

SubtractExprs subtractBits(
    const BoolExprBits& lhs,
    const BoolExprBits& rhs) {
  if (lhs.size() != rhs.size()) {
    throw std::runtime_error("DIVMOD subtract width mismatch");  // LCOV_EXCL_LINE
  }

  SubtractExprs result;
  result.difference.resize(lhs.size());
  BoolExpr* borrow = BoolExpr::createFalse();
  for (size_t bit = 0; bit < lhs.size(); ++bit) {
    const auto lhsXorRhs = BoolExpr::Xor(lhs[bit], rhs[bit]);
    result.difference[bit] = BoolExpr::Xor(lhsXorRhs, borrow);
    borrow = BoolExpr::Or(
        BoolExpr::And(
            BoolExpr::Not(lhs[bit]),
            BoolExpr::Or(rhs[bit], borrow)),
        BoolExpr::And(rhs[bit], borrow));
  }
  result.borrow = borrow;
  return result;
}

BoolExprBits conditionalNegate(
    const BoolExprBits& bits,
    BoolExpr* negate) {
  BoolExprBits result(bits.size());
  BoolExpr* carry = negate;
  for (size_t bit = 0; bit < bits.size(); ++bit) {
    BoolExpr* inverted = BoolExpr::Xor(bits[bit], negate);
    result[bit] = BoolExpr::Xor(inverted, carry);
    carry = BoolExpr::And(inverted, carry);
  }
  return result;
}

DivModExprs buildUnsignedDivMod(
    const BoolExprBits& dividend,
    const BoolExprBits& divisor) {
  if (dividend.empty() || dividend.size() != divisor.size()) {
    throw std::runtime_error("DIVMOD operand width mismatch");  // LCOV_EXCL_LINE
  }

  const size_t width = dividend.size();
  DivModExprs result;
  result.quotient.assign(width, BoolExpr::createFalse());

  BoolExprBits remainder(width + 1, BoolExpr::createFalse());
  BoolExprBits extendedDivisor = divisor;
  extendedDivisor.push_back(BoolExpr::createFalse());

  for (size_t dividendBit = width; dividendBit-- > 0;) {
    BoolExprBits shifted(width + 1);
    shifted[0] = dividend[dividendBit];
    for (size_t bit = 1; bit <= width; ++bit) {
      shifted[bit] = remainder[bit - 1];
    }

    const auto subtraction = subtractBits(shifted, extendedDivisor);
    BoolExpr* takeDifference = BoolExpr::Not(subtraction.borrow);
    result.quotient[dividendBit] = takeDifference;
    for (size_t bit = 0; bit <= width; ++bit) {
      remainder[bit] = makeIte(
          takeDifference, subtraction.difference[bit], shifted[bit]);
    }
  }

  result.remainder.assign(remainder.begin(), remainder.begin() + width);
  return result;
}

DivModExprs buildDivMod(
    const BoolExprBits& dividend,
    const BoolExprBits& divisor,
    bool isSigned) {
  if (!isSigned) {
    return buildUnsignedDivMod(dividend, divisor);
  }

  BoolExpr* dividendSign = dividend.back();
  BoolExpr* divisorSign = divisor.back();
  auto magnitudeResult = buildUnsignedDivMod(
      conditionalNegate(dividend, dividendSign),
      conditionalNegate(divisor, divisorSign));
  magnitudeResult.quotient = conditionalNegate(
      magnitudeResult.quotient,
      BoolExpr::Xor(dividendSign, divisorSign));
  magnitudeResult.remainder = conditionalNegate(
      magnitudeResult.remainder, dividendSign);
  return magnitudeResult;
}

BoolExpr* buildDivModTruthTableExpr(
    const SNLTruthTable& table,
    uint32_t arity,
    const SNLTruthTableTree::Node* node,
    naja::DNL::DNLID isoID) {
  const uint32_t width = table.getDivModWidth();
  if (arity != width * 2 || node == nullptr) {
    throw std::runtime_error("DIVMOD truth table metadata mismatch");  // LCOV_EXCL_LINE
  }

  std::lock_guard<std::mutex> lock(divModBuildMutex);
  if (isoID != naja::DNL::DNLID_MAX) {
    const auto cached = Tree2BoolExpr::iso2boolExpr_.find(isoID);
    if (cached != Tree2BoolExpr::iso2boolExpr_.end() &&
        cached->second != nullptr && cached->second->isValid()) {
      return cached->second;
    }
  }

  // Naja's packed [WIDTH-1:0] operand terms are flattened MSB first.
  // The divider helpers use conventional LSB-first vectors.
  BoolExprBits dividend(width);
  BoolExprBits divisor(width);
  for (uint32_t bit = 0; bit < width; ++bit) {
    dividend[bit] = getChildFETS(width - 1 - bit);
    divisor[bit] = getChildFETS(width * 2 - 1 - bit);
  }

  const auto expressions =
      buildDivMod(dividend, divisor, table.isDivModSigned());
  const auto& currentTerm =
      naja::DNL::get()->getDNLTerminalFromID(node->data.termid);
  const auto& instance = currentTerm.getDNLInstance();
  const auto* model = instance.getSNLModel();
  if (!NLDB0::isDivMod(model)) {
    throw std::runtime_error("DIVMOD truth table used by a non-divmod model");  // LCOV_EXCL_LINE
  }

  const auto* quotientTerm = NLDB0::getDivModQuotient(model);
  const auto* remainderTerm = NLDB0::getDivModRemainder(model);
  for (naja::DNL::DNLID termID = instance.getTermIndexes().first;
       termID != naja::DNL::DNLID_MAX &&
       termID <= instance.getTermIndexes().second;
       ++termID) {
    const auto& term = naja::DNL::get()->getDNLTerminalFromID(termID);
    const auto* bitTerm = term.getSnlBitTerm();
    if (bitTerm->getDirection() != SNLBitTerm::Direction::Output) {
      continue;
    }

    const auto bit = static_cast<size_t>(bitTerm->getBit());
    if (bit >= width) {
      throw std::runtime_error("DIVMOD output bit is out of range");  // LCOV_EXCL_LINE
    }
    BoolExpr* expression = nullptr;
    if (bitTerm->getID() == quotientTerm->getID()) {
      expression = expressions.quotient[bit];
    } else if (bitTerm->getID() == remainderTerm->getID()) {
      expression = expressions.remainder[bit];
    } else {
      continue;  // LCOV_EXCL_LINE
    }

    const auto outputIsoID = term.getIsoID();
    if (outputIsoID != naja::DNL::DNLID_MAX) {
      Tree2BoolExpr::iso2boolExpr_.insert({outputIsoID, expression});
    }
  }

  const auto outputBit = table.getDivModOutputBit();
  BoolExpr* selected =
      table.getDivModResult() == SNLTruthTable::DivModResult::QUOTIENT
          ? expressions.quotient[outputBit]
          : expressions.remainder[outputBit];
  if (isoID != naja::DNL::DNLID_MAX) {
    const auto cached = Tree2BoolExpr::iso2boolExpr_.find(isoID);
    if (cached != Tree2BoolExpr::iso2boolExpr_.end()) {
      selected = cached->second;
    }
  }
  return selected;
}

std::mutex wordBuildMutex;

BoolExprBits addBits(const BoolExprBits& lhs, const BoolExprBits& rhs) {
  BoolExprBits sum(lhs.size());
  BoolExpr* carry = BoolExpr::createFalse();
  for (size_t bit = 0; bit < lhs.size(); ++bit) {
    BoolExpr* half = BoolExpr::Xor(lhs[bit], rhs[bit]);
    sum[bit] = BoolExpr::Xor(half, carry);
    carry = BoolExpr::Or(
        BoolExpr::And(lhs[bit], rhs[bit]), BoolExpr::And(half, carry));
  }
  return sum;
}

// An operand of a multiplication without the bits that only extend it:
// copies of its top bit, or zeros (Mathur and Saluja, "Improved merging of
// datapath operators using information content and required precision
// analysis", DAC 2001, section 2: an extension pads copies of one bit to the
// left of a signal).
struct Factor {
  BoolExprBits bits;
  bool isSigned = false;

  // Bit `index` of the operand at any width.
  BoolExpr* at(size_t index) const {
    return index < bits.size() ? bits[index] : isSigned ? bits.back() : BoolExpr::createFalse();
  }
};

Factor withoutExtension(const BoolExprBits& bits) {
  BoolExpr* top = bits.back();
  size_t width = bits.size();
  while (width > 1 && bits[width - 2] == top) {
    --width;
  }
  Factor factor;
  factor.isSigned = width != bits.size() && top != BoolExpr::createFalse();
  if (top == BoolExpr::createFalse() && width > 1) {
    --width;
  }
  factor.bits.assign(bits.begin(), bits.begin() + width);
  return factor;
}

// The rows of lhs * rhs: one per bit of rhs, then `addend` if there is one.
// The row of the sign bit of rhs has a negative weight and is added as its
// complement and a one (Kiran and Prashar, "FPGA implementation of high speed
// Baugh-Wooley multiplier using decomposition logic", 2015, section 2: the
// negative terms are added as their opposites; Bewick, "Fast multiplication:
// algorithms and implementation", PhD thesis, Stanford, 1994, section 2.2.3:
// complement the bits and add one). The order of the rows, from the last bit
// of rhs to the first with the addend and the one at the end, is our own
// choice: it does not change the sum.
std::vector<BoolExprBits> productRows(const Factor& lhs, const Factor& rhs, size_t width,
                                      const BoolExprBits* addend) {
  std::vector<BoolExprBits> rows;
  const size_t count = std::min(rhs.bits.size(), width);
  for (size_t shift = count; shift-- > 0;) {
    const bool negative = rhs.isSigned && shift + 1 == rhs.bits.size();
    BoolExprBits row(width, BoolExpr::createFalse());
    for (size_t bit = shift; bit < width; ++bit) {
      BoolExpr* factor = lhs.at(bit - shift);
      row[bit] = BoolExpr::And(negative ? BoolExpr::Not(factor) : factor, rhs.bits[shift]);
    }
    rows.push_back(std::move(row));
  }
  if (addend != nullptr) {
    rows.push_back(*addend);
  }
  if (rhs.isSigned && count == rhs.bits.size()) {
    BoolExprBits one(width, BoolExpr::createFalse());
    one[count - 1] = rhs.bits.back();
    rows.push_back(std::move(one));
  }
  return rows;
}

// Carry-save addition: full adders turn three rows into two until two rows
// are left, which one adder sums (the Wallace tree as described in
// Oklobdzija, "High-speed VLSI arithmetic units: adders and multipliers",
// 1999, section "Wallace/Dadda multiplier"). Rows left over wait for the next
// stage.
BoolExprBits addRows(std::vector<BoolExprBits> rows) {
  const size_t width = rows.front().size();
  while (rows.size() > 2) {
    std::vector<BoolExprBits> next;
    size_t row = 0;
    for (; row + 2 < rows.size(); row += 3) {
      const auto& x = rows[row];
      const auto& y = rows[row + 1];
      const auto& z = rows[row + 2];
      BoolExprBits sum(width), carry(width, BoolExpr::createFalse());
      for (size_t bit = 0; bit < width; ++bit) {
        BoolExpr* half = BoolExpr::Xor(x[bit], y[bit]);
        sum[bit] = BoolExpr::Xor(half, z[bit]);
        if (bit + 1 < width) {
          carry[bit + 1] = BoolExpr::Or(BoolExpr::And(x[bit], y[bit]), BoolExpr::And(half, z[bit]));
        }
      }
      next.push_back(std::move(sum));
      next.push_back(std::move(carry));
    }
    for (; row < rows.size(); ++row) {
      next.push_back(std::move(rows[row]));
    }
    rows = std::move(next);
  }
  return rows.size() == 1 ? rows.front() : addBits(rows[0], rows[1]);
}

// The products built so far, by their top bit, for a sum that reads one. They
// are forgotten when expressions are deleted.
struct Product {
  BoolExprBits bits;
  Factor lhs;
  Factor rhs;
};
std::unordered_map<BoolExpr*, std::vector<Product>> products;
size_t productsGeneration = 0;

std::unordered_map<BoolExpr*, std::vector<Product>>& liveProducts() {
  if (productsGeneration != BoolExprCache::generation()) {
    products.clear();
    productsGeneration = BoolExprCache::generation();
  }
  return products;
}

// The low WIDTH bits of lhs * rhs, as the sum of its rows. The shorter
// operand gives the rows.
BoolExprBits multiplyBits(const BoolExprBits& lhs, const BoolExprBits& rhs) {
  const size_t width = lhs.size();
  Product product{{}, withoutExtension(lhs), withoutExtension(rhs)};
  if (product.rhs.bits.size() > product.lhs.bits.size()) {
    std::swap(product.lhs, product.rhs);
  }
  product.bits = addRows(productRows(product.lhs, product.rhs, width, nullptr));
  const BoolExprBits result = product.bits;
  liveProducts()[result.back()].push_back(std::move(product));
  return result;
}

// lhs + rhs. Where one of them is a product, the other one is one more of its
// rows, as in a multiplier that adds a value to its product.
BoolExprBits addWithProduct(const BoolExprBits& lhs, const BoolExprBits& rhs) {
  auto& known = liveProducts();
  for (const auto& [sum, addend] : {std::pair(&lhs, &rhs), std::pair(&rhs, &lhs)}) {
    const auto found = known.find(sum->back());
    if (found == known.end()) {
      continue;
    }
    for (const auto& product : found->second) {
      if (product.bits == *sum) {
        return addRows(productRows(product.lhs, product.rhs, sum->size(), addend));
      }
    }
  }
  return addBits(lhs, rhs);
}

// Barrel shifter: stage s moves the data by 2^s when count bit s is set.
// Bits shifted in are zero, or the original sign bit for an arithmetic
// right shift, which also covers counts of the width or more.
BoolExprBits shiftBits(
    const BoolExprBits& data,
    const BoolExprBits& count,
    bool right,
    bool arithmetic) {
  const size_t width = data.size();
  BoolExpr* fill = right && arithmetic ? data.back() : BoolExpr::createFalse();
  BoolExprBits result = data;
  for (size_t stage = 0; stage < count.size(); ++stage) {
    const size_t distance = stage < 63 ? size_t{1} << stage : width;
    BoolExprBits shifted(width);
    for (size_t bit = 0; bit < width; ++bit) {
      if (right) {
        shifted[bit] = bit + distance < width ? result[bit + distance] : fill;
      } else {
        shifted[bit] = bit >= distance ? result[bit - distance]
                                       : BoolExpr::createFalse();
      }
    }
    for (size_t bit = 0; bit < width; ++bit) {
      result[bit] = makeIte(count[stage], shifted[bit], result[bit]);
    }
  }
  return result;
}

BoolExpr* buildWordTruthTableExpr(
    const SNLTruthTable& table,
    uint32_t arity,
    const SNLTruthTableTree::Node* node,
    naja::DNL::DNLID isoID) {
  const auto& word = table.getWordMetadata();
  const auto type = table.getGenericType();
  const uint32_t secondWidth =
      type == SNLTruthTable::GenericType::SHIFT ? word.countWidth : word.width;
  if (arity != word.width + secondWidth || node == nullptr) {
    throw std::runtime_error("Word arithmetic truth table metadata mismatch");  // LCOV_EXCL_LINE
  }

  std::lock_guard<std::mutex> lock(wordBuildMutex);
  if (isoID != naja::DNL::DNLID_MAX) {
    const auto cached = Tree2BoolExpr::iso2boolExpr_.find(isoID);
    if (cached != Tree2BoolExpr::iso2boolExpr_.end() &&
        cached->second != nullptr && cached->second->isValid()) {
      return cached->second;
    }
  }

  BoolExprBits first(word.width);
  BoolExprBits second(secondWidth);
  for (uint32_t bit = 0; bit < word.width; ++bit) {
    first[bit] = getChildFETS(word.width - 1 - bit);
  }
  for (uint32_t bit = 0; bit < secondWidth; ++bit) {
    second[bit] = getChildFETS(word.width + secondWidth - 1 - bit);
  }
  BoolExprBits outputs;
  switch (type) {
    case SNLTruthTable::GenericType::ADD_SUB:
      outputs = word.subtract ? subtractBits(first, second).difference
                              : addWithProduct(first, second);
      break;
    case SNLTruthTable::GenericType::MULTIPLY:
      outputs = multiplyBits(first, second);
      break;
    case SNLTruthTable::GenericType::EQUAL:
    case SNLTruthTable::GenericType::LESS_THAN: {
      // One output bit. From the least significant bit up, the highest bit
      // where the operands differ decides; a signed comparison reads the
      // sign bit the other way round.
      BoolExpr* equal = BoolExpr::createTrue();
      BoolExpr* less = BoolExpr::createFalse();
      for (uint32_t bit = 0; bit < word.width; ++bit) {
        BoolExpr* differ = BoolExpr::Xor(first[bit], second[bit]);
        const bool sign = word.isSigned && bit + 1 == word.width;
        equal = BoolExpr::And(equal, BoolExpr::Not(differ));
        less = makeIte(differ, sign ? first[bit] : second[bit], less);
      }
      outputs = {type == SNLTruthTable::GenericType::EQUAL ? equal : less};
      break;
    }
    default:
      outputs = shiftBits(first, second, word.right, word.arithmetic);
      break;
  }

  const auto& currentTerm =
      naja::DNL::get()->getDNLTerminalFromID(node->data.termid);
  const auto& instance = currentTerm.getDNLInstance();
  for (naja::DNL::DNLID termID = instance.getTermIndexes().first;
       termID != naja::DNL::DNLID_MAX &&
       termID <= instance.getTermIndexes().second;
       ++termID) {
    const auto& term = naja::DNL::get()->getDNLTerminalFromID(termID);
    const auto* bitTerm = term.getSnlBitTerm();
    if (bitTerm->getDirection() != SNLBitTerm::Direction::Output) {
      continue;
    }
    const auto bit = static_cast<size_t>(bitTerm->getBit());
    if (bit >= outputs.size()) {
      throw std::runtime_error("Word arithmetic output bit is out of range");  // LCOV_EXCL_LINE
    }
    const auto outputIsoID = term.getIsoID();
    if (outputIsoID != naja::DNL::DNLID_MAX) {
      Tree2BoolExpr::iso2boolExpr_.insert({outputIsoID, outputs[bit]});
    }
  }

  BoolExpr* selected = outputs[word.outputBit];
  if (isoID != naja::DNL::DNLID_MAX) {
    const auto cached = Tree2BoolExpr::iso2boolExpr_.find(isoID);
    if (cached != Tree2BoolExpr::iso2boolExpr_.end()) {
      selected = cached->second;
    }
  }
  return selected;
}

// Dynamic part selects.  naja's VECTOR_SELECT reads a window of DATA at a
// signed or unsigned OFFSET and VECTOR_UPDATE overwrites a window of BASE
// there.  Every output bit has its own table whose candidates are the window
// bits an OFFSET value would place at that output; the OFFSET bits arrive most
// significant bit first after the data they index and are decoded as one mux
// tree that prunes every address prefix no candidate uses.
struct OffsetCandidate {
  int64_t offset;
  BoolExpr* value;
};

// naja's evaluators skip offsets the ABITS-bit OFFSET cannot hold instead of
// aliasing them modulo 2^ABITS.
bool isOffsetRepresentable(int64_t offset, uint32_t addressSize, bool isSigned) {
  if (!isSigned && offset < 0) {
    return false;
  }
  if (addressSize >= 64) {
    return true;
  }
  if (isSigned) {
    const int64_t limit = int64_t{1} << (addressSize - 1);
    return offset >= -limit && offset < limit;
  }
  return static_cast<uint64_t>(offset) < (uint64_t{1} << addressSize);
}

// Bit `bit` of the two's complement pattern naja compares OFFSET against; bits
// past the 64 of the offset value repeat its sign.
bool offsetPatternBit(int64_t offset, uint32_t bit) {
  if (bit < 64) {
    return ((static_cast<uint64_t>(offset) >> bit) & 1) != 0;
  }
  return offset < 0;
}

// Decodes OFFSET from its most significant bit (child `offsetChildBase`) down.
// `candidates` are the values still consistent with the decoded prefix and
// `miss` is the result when none remains.
BoolExpr* decodeOffsetCandidates(
    const std::vector<OffsetCandidate>& candidates,
    uint32_t addressSize,
    uint32_t addressIndex,
    size_t offsetChildBase,
    BoolExpr* miss) {
  if (candidates.empty()) {
    return miss;
  }
  if (addressIndex == addressSize) {
    // Representable offsets have distinct patterns, so one candidate is left.
    assert(candidates.size() == 1);
    return candidates.front().value;
  }
  const uint32_t bit = addressSize - 1 - addressIndex;
  std::vector<OffsetCandidate> low;
  std::vector<OffsetCandidate> high;
  for (const auto& candidate : candidates) {
    (offsetPatternBit(candidate.offset, bit) ? high : low).push_back(candidate);
  }
  BoolExpr* lowExpr = decodeOffsetCandidates(
      low, addressSize, addressIndex + 1, offsetChildBase, miss);
  BoolExpr* highExpr = decodeOffsetCandidates(
      high, addressSize, addressIndex + 1, offsetChildBase, miss);
  if (lowExpr == highExpr) {
    return lowExpr;
  }
  return makeIte(getChildFETS(offsetChildBase + addressIndex), highExpr, lowExpr);
}

}  // namespace

// Output bit o of a VECTOR_SELECT reads DATA[OFFSET + o].  Dependencies: DATA
// most significant bit first, then OFFSET most significant bit first.  A window
// bit past either end of DATA is X in naja's model and reads the unknown-read
// variable of the output's iso here (Tree2BoolExpr::unknownReadVar), which SEC
// models as permanently-X state like an X literal; an encoding without X skips
// the output instead.  An offset width whose every pattern hits DATA needs no
// unknown read.
BoolExpr* buildVectorSelectTruthTableExpr(
    const SNLTruthTable& tbl, uint32_t k, naja::DNL::DNLID isoID) {
  const auto& select = tbl.getVectorSelectMetadata();
  if (k != select.width + select.addressSize) {
    throw std::runtime_error("VECTOR_SELECT truth table arity mismatch");
  }
  std::vector<OffsetCandidate> candidates;
  for (uint32_t dataBit = 0; dataBit < select.width; ++dataBit) {
    const int64_t offset =
        static_cast<int64_t>(dataBit) - static_cast<int64_t>(select.outputBit);
    if (!isOffsetRepresentable(offset, select.addressSize, select.isSigned)) {
      continue;
    }
    candidates.push_back({offset, getChildFETS(select.width - 1 - dataBit)});
  }
  // The candidates are distinct representable offsets, so DATA covers every
  // one of the 2^ABITS offset patterns exactly when there are that many.
  const bool everyOffsetHits =
      select.addressSize < 64 &&
      candidates.size() == (uint64_t{1} << select.addressSize);
  BoolExpr* miss = BoolExpr::createFalse();
  if (!everyOffsetHits) {
    miss = BoolExpr::Var(Tree2BoolExpr::unknownReadVar(
        isoID,
        "VECTOR_SELECT output bit " + std::to_string(select.outputBit) +
            " reads past its " + std::to_string(select.width) +
            "-bit vector for some offset (X in naja's model)"));
  }
  return decodeOffsetCandidates(
      candidates, select.addressSize, 0, select.width, miss);
}

// Output bit o of a VECTOR_UPDATE is DATA[o - OFFSET] when EN holds and that
// window bit exists, else BASE[o].  Dependencies: BASE[o], DATA most
// significant bit first, OFFSET most significant bit first, EN.
BoolExpr* buildVectorUpdateTruthTableExpr(const SNLTruthTable& tbl, uint32_t k) {
  const auto& update = tbl.getVectorUpdateMetadata();
  if (k != update.updateWidth + update.addressSize + 2) {
    throw std::runtime_error("VECTOR_UPDATE truth table arity mismatch");
  }
  BoolExpr* base = getChildFETS(0);
  BoolExpr* enable = getChildFETS(k - 1);
  std::vector<OffsetCandidate> candidates;
  for (uint32_t dataBit = 0; dataBit < update.updateWidth; ++dataBit) {
    const int64_t offset =
        static_cast<int64_t>(update.outputBit) - static_cast<int64_t>(dataBit);
    if (!isOffsetRepresentable(offset, update.addressSize, update.isSigned)) {
      continue;
    }
    candidates.push_back(
        {offset, getChildFETS(1 + update.updateWidth - 1 - dataBit)});
  }
  BoolExpr* written = decodeOffsetCandidates(
      candidates, update.addressSize, 0, 1 + update.updateWidth, base);
  return makeIte(enable, written, base);
}

BoolExpr* buildGenericTruthTableExpr(
    const SNLTruthTable& tbl,
    uint32_t k,
    const SNLTruthTableTree::Node* node,
    naja::DNL::DNLID isoID) {
  assert(k > 0);

  BoolExpr* expr = getChildFETS(0);
  switch (tbl.getGenericType()) {
    case SNLTruthTable::GenericType::AND:
    case SNLTruthTable::GenericType::NAND:
      for (uint32_t j = 1; j < k; ++j) {
        expr = BoolExpr::And(expr, getChildFETS(j));
      }
      if (tbl.getGenericType() == SNLTruthTable::GenericType::NAND) {
        expr = BoolExpr::Not(expr);
      }
      return expr;
    case SNLTruthTable::GenericType::OR:
    case SNLTruthTable::GenericType::NOR:
      for (uint32_t j = 1; j < k; ++j) {
        expr = BoolExpr::Or(expr, getChildFETS(j));
      }
      if (tbl.getGenericType() == SNLTruthTable::GenericType::NOR) {
        expr = BoolExpr::Not(expr);
      }
      return expr;
    case SNLTruthTable::GenericType::XOR:
    case SNLTruthTable::GenericType::XNOR:
      for (uint32_t j = 1; j < k; ++j) {
        expr = BoolExpr::Xor(expr, getChildFETS(j));
      }
      if (tbl.getGenericType() == SNLTruthTable::GenericType::XNOR) {
        expr = BoolExpr::Not(expr);
      }
      return expr;
    case SNLTruthTable::GenericType::TABLE_SELECT:
      return buildTableSelectTruthTableExpr(tbl, k);
    case SNLTruthTable::GenericType::ROM:
      return buildRomTruthTableExpr(tbl, k);
    case SNLTruthTable::GenericType::VECTOR_SELECT:
      return buildVectorSelectTruthTableExpr(tbl, k, isoID);
    case SNLTruthTable::GenericType::VECTOR_UPDATE:
      return buildVectorUpdateTruthTableExpr(tbl, k);
    case SNLTruthTable::GenericType::DIVMOD:
      return buildDivModTruthTableExpr(tbl, k, node, isoID);
    case SNLTruthTable::GenericType::ADD_SUB:
    case SNLTruthTable::GenericType::MULTIPLY:
    case SNLTruthTable::GenericType::SHIFT:
    case SNLTruthTable::GenericType::EQUAL:
    case SNLTruthTable::GenericType::LESS_THAN:
      return buildWordTruthTableExpr(tbl, k, node, isoID);
    case SNLTruthTable::GenericType::NONE:
      // LCOV_EXCL_START
      // LCOV_DISABLED_START
      break;
      // LCOV_DISABLED_STOP
      // LCOV_EXCL_STOP
  }
  // LCOV_EXCL_START
  // LCOV_DISABLED_START
  throw std::runtime_error("Unsupported generic truth table type");
  // LCOV_DISABLED_STOP
  // LCOV_EXCL_STOP
}

BoolExpr* buildGenericTruthTableExpr(const SNLTruthTable& tbl, uint32_t k) {
  return buildGenericTruthTableExpr(
      tbl, k, nullptr, naja::DNL::DNLID_MAX);
}

// A cube is a product term: `first` selects the inputs it tests and `second`
// gives their required values.
using Cube = std::pair<uint64_t, uint64_t>;

// Wider tables keep one term per row: merging is exponential in the inputs.
constexpr uint32_t kMaxPrimeImplicantInputs = 10;

// Returns the prime implicants of the table over its relevant inputs. A sum of
// all prime implicants agrees with a sum of rows on 0/1 inputs, and unlike it
// stays exact when an input is unknown in ternary (dual-rail) evaluation: a
// known select decides a mux whatever the unselected input is.
//
// Merging strategy (the first half of Quine-McCluskey):
//   1. Start with one cube per table row whose output is 1.
//   2. Merge two cubes that test the same inputs and differ in exactly one of
//      them into a cube that no longer tests that input.
//   3. Repeat on the merged cubes until nothing merges.
//   4. Every cube that was never merged is a prime implicant.
//
// Example, out = rst OR s: the rows (rst=1, s=0) and (rst=1, s=1) merge into
// the cube `rst`, which evaluates to 1 even when s is unknown.
//
// All prime implicants are kept, not a minimal cover: dropping a redundant one
// would lose exactness on unknown inputs.
static const std::vector<Cube>& primeImplicants(const SNLTruthTable& tbl,
                                                uint32_t k) {
  thread_local std::vector<Cube> level, next, primes;
  thread_local std::vector<char> merged;
  uint64_t relevant = 0;
  uint32_t relevantCount = 0;
  for (uint32_t j = 0; j < k; ++j) {
    if (getRelevantETS(j)) {
      relevant |= uint64_t{1} << j;
      ++relevantCount;
    }
  }
  const auto sortUnique = [](std::vector<Cube>& cubes) {
    std::sort(cubes.begin(), cubes.end());
    cubes.erase(std::unique(cubes.begin(), cubes.end()), cubes.end());
  };
  level.clear();
  primes.clear();
  const uint64_t rows = uint64_t{1} << k;
  for (uint64_t m = 0; m < rows; ++m) {
    if (tbl.bits().bit(m)) {
      level.emplace_back(relevant, m & relevant);
    }
  }
  sortUnique(level);
  if (relevantCount > kMaxPrimeImplicantInputs) {
    primes = level;
    return primes;
  }
  while (!level.empty()) {
    next.clear();
    merged.assign(level.size(), 0);
    for (size_t i = 0; i < level.size(); ++i) {
      const auto [care, value] = level[i];
      for (uint64_t bits = care; bits != 0; bits &= bits - 1) {
        const uint64_t bit = bits & (~bits + 1);
        // Two cubes that differ in one tested input merge into one that
        // no longer tests it.
        if (std::binary_search(level.begin(), level.end(),
                               Cube{care, value ^ bit})) {
          merged[i] = 1;
          next.emplace_back(care & ~bit, value & ~bit);
        }
      }
    }
    for (size_t i = 0; i < level.size(); ++i) {
      if (!merged[i]) {
        primes.push_back(level[i]);
      }
    }
    sortUnique(next);
    level.swap(next);
  }
  std::sort(primes.begin(), primes.end());
  return primes;
}

// Frame type used for explicit stack-based post-order traversal.
// Each frame holds a pointer to a node and a boolean indicating whether
// the node has been visited (post-visit) or not (pre-visit).
using Frame = std::pair<const SNLTruthTableTree::Node*, bool>;
thread_local std::vector<Frame, tbb::tbb_allocator<Frame>> stackETS;

std::vector<Frame, tbb::tbb_allocator<Frame>>& getStackETS() {
  return stackETS;
}

// Main conversion routine: converts an SNLTruthTableTree into a BoolExpr.
// The varNames vector maps SNL variable indices to desired variable IDs
// (or special markers like 0/1 for constants).
BoolExpr* Tree2BoolExpr::convert(
  const SNLTruthTableTree& tree, const std::vector<size_t>& varNames) {

  const auto root = tree.getRoot();
  if (!root) {
    // LCOV_EXCL_START
    return nullptr; // LCOV_EXCL_LINE
    // LCOV_EXCL_STOP
  }

  // Determine maximum node ID to size memoization structures.
  size_t maxID = tree.getMaxID();

  // 2) memo table: clear and reserve memoization storage for all node IDs.
  clearMemoETS();
  reserveMemoETS(maxID + 1);

  // 3) post-order build using an explicit stack to avoid recursion.
  auto & stack = getStackETS();
  stack.clear();
  stack.emplace_back(root.get(), false);

  while (!stack.empty()) {
    Frame f = stack.back();
    stack.pop_back();
    const SNLTruthTableTree::Node* node = f.first;

    naja::DNL::DNLID isoID = naja::DNL::DNLID_MAX;
    if (node->type != SNLTruthTableTree::Node::Type::Input) {
      isoID = naja::DNL::get()->getDNLTerminalFromID(node->data.termid).getIsoID();
    }

    bool visited = f.second;
    size_t id = node->nodeID;

    if (!visited) {
      // Pre-visit: attempt to reuse an existing BoolExpr from iso2boolExpr_
      // if the node corresponds to a DNL terminal that was already converted.
      if (isoID != naja::DNL::DNLID_MAX) {
        auto it = iso2boolExpr_.find(isoID);
        if (it != iso2boolExpr_.end() && it->second != nullptr &&
            it->second->isValid()) {
          setMemoETS(id, it->second);
        }
      }
      // If memo already contains an expression for this node, skip processing.
      if (getMemoETS(id) != nullptr) {
        continue;
      }

      // If node is a Table or P node, push it back as visited and push children.
      if (node->type == SNLTruthTableTree::Node::Type::Table || node->type == SNLTruthTableTree::Node::Type::P) {
        stack.emplace_back(node, true);
        for (const auto& c : node->childrenIds) stack.emplace_back(node->tree->nodeFromId(c).get(), false);
      } else {
        // Input node handling: map input nodes to variables or constants.
        assert(node->type == SNLTruthTableTree::Node::Type::Input);
        if (node->parentIds.size() > 1) {
          #ifdef DEBUG_PRINTS
          // Debug logging for inputs with multiple parents (should be rare).
          for (const auto& pid : node->parentIds) {
            DEBUG_LOG("%s\n", naja::DNL::get()->getDNLTerminalFromID(tree.nodeFromId(pid)->data.termid)
                     .getSnlBitTerm()->getString().c_str());
            DEBUG_LOG("of model %s\n", naja::DNL::get()->getDNLTerminalFromID(tree.nodeFromId(pid)->data.termid)
                   .getDNLInstance().getSNLModel()->getString().c_str());
          }
          #endif
        // LCOV_EXCL_START
        }  // LCOV_EXCL_LINE
        // LCOV_EXCL_STOP
        if (node->parentIds.empty()) { 
          // LCOV_EXCL_START
          // LCOV_DISABLED_START
          throw std::runtime_error("Input node has no parent"); 
          // LCOV_DISABLED_STOP
          // LCOV_EXCL_STOP
        }
        assert(node->parentIds.size() == 1);
        SNLTruthTableTree::Node* const parent = node->tree->nodeFromId(node->parentIds[0]).get();
        assert(parent && parent->type == SNLTruthTableTree::Node::Type::P);
        if (isoID != naja::DNL::DNLID_MAX) {
          // LCOV_EXCL_START
          // LCOV_DISABLED_START
          throw std::runtime_error(
          // LCOV_DISABLED_STOP
              "Input node unexpectedly has a cacheable iso ID");
          // LCOV_EXCL_STOP
        }
        assert(parent->data.termid < varNames.size());
        const auto& name = varNames[parent->data.termid];
        if (name == (size_t)-1) {
          // LCOV_EXCL_START
          // LCOV_DISABLED_START
          throw std::runtime_error("Input variable index is SIZE_MAX");
          // LCOV_DISABLED_STOP
          // LCOV_EXCL_STOP
        }
        // Special handling for constant mappings: 0 -> false, 1 -> true.
        if (name == 0) {
           BoolExpr* expr = BoolExpr::createFalse();
           setMemoETS(id, expr);
        } else if (name == 1) {
           BoolExpr* expr = BoolExpr::createTrue();
           setMemoETS(id, expr);
        } else {
          // Normal variable mapping.
          BoolExpr* expr = BoolExpr::Var(name);
          setMemoETS(id, expr);
        }
      }
    } else {
      // Post-visit: node is a Table or P node and all children have been processed.
      const SNLTruthTable& tbl = node->getTruthTable();
      DEBUG_LOG("Processing node ID %zu with table:\n%s\n", id, tbl.toString().c_str());
      uint32_t k = tbl.size();
      DEBUG_LOG("Node ID %zu has %u inputs\n", id, k);

      if (tbl.all0() || tbl.all1()) {
        BoolExpr* expr =
            tbl.all1() ? BoolExpr::createTrue() : BoolExpr::createFalse();
        if (isoID != naja::DNL::DNLID_MAX) {
          auto result = iso2boolExpr_.insert({isoID, expr});
          if (!result.second) {
            // LCOV_EXCL_START
            expr = result.first->second;  // LCOV_EXCL_LINE
          }  // LCOV_EXCL_LINE
          // LCOV_EXCL_STOP
        }
        setMemoETS(id, expr);
        continue;
      }

      {
        // Gather child BoolExpr pointers into a temporary array for quick access.
        clearChildFETS();
        reserveChildFETS(k);
        for (uint32_t i = 0; i < k; ++i) {
          size_t cid = node->tree->nodeFromId(node->childrenIds[i])->nodeID;
          setChildFETS(i, getMemoETS(cid));
        }

        if (tbl.isGeneric()) {
          BoolExpr* expr = buildGenericTruthTableExpr(tbl, k, node, isoID);
          if (isoID != naja::DNL::DNLID_MAX) {
            // LCOV_EXCL_START
            // The duplicate insert path only happens through concurrent reuse of
            // the same isoID during conversion.
            auto result = iso2boolExpr_.insert({isoID, expr});
            if (!result.second) {
              // LCOV_DISABLED_START
              expr = result.first->second;
            }
            // LCOV_DISABLED_STOP
            // LCOV_EXCL_STOP
          }
          setMemoETS(id, expr);
          continue;
        }

        const uint64_t rows = uint64_t{1} << k;
        DEBUG_LOG("Node ID %zu has %llu rows\n", id, rows);

        // Determine which inputs actually matter for this truth table.
        // For each input j, check if flipping bit j changes the table output.
        clearRelevantETS();
        reserveRelevantETSwithFalse(k);
        for (uint32_t j = 0; j < k; ++j) {
          for (uint64_t m = 0; m < rows; ++m) {
            bool b0 = tbl.bits().bit(m);
            bool b1 = tbl.bits().bit(m ^ (uint64_t{1} << j));
            if (b0 != b1) { setRelevantETS(j, true); break; }
          }
        }

        // Count how many inputs are relevant.
        size_t numRelIdx = 0;
        for (uint32_t j = 0; j < k; ++j) {
          if (getRelevantETS(j)) {
            numRelIdx++;
          }
        }

        // The algorithm expects at least one relevant input for a PI node.
        assert(numRelIdx > 0 && "No relevant inputs for node");
        {
          // Build DNF terms from the prime implicants of the table.
          // For each one, create a conjunction of literals for the inputs it tests.
          clearTermsETS();
          for (const auto& [care, m] : primeImplicants(tbl, k)) {
            BoolExpr* term = nullptr;
            bool firstLit = true;
            BoolExpr* lit = nullptr;
            // For each tested input, pick the literal (child or its negation)
            // according to its required value.
            for (uint32_t j = 0; j < k; ++j) { 
              if (((care >> j) & 1) == 0) {
                continue;
              }
              bool bit1 = ((m >> j) & 1) != 0;
              lit = bit1 ? getChildFETS(j) : BoolExpr::Not(getChildFETS(j));
              if (firstLit) { term = lit; firstLit = false; }
              else { assert(term != nullptr); assert(lit != nullptr); term = BoolExpr::And(term, lit); }
            }
            // Only push the term if at least one literal was included.
            if (term) { pushBackTermsETS(std::move(term)); }
          }

          // There must be at least one term for a PI node.
          assert(!emptyTermsETS()); // Should be a PI

          {
            // Fold the list of terms into a single expression by OR-ing them.
            BoolExpr* expr = getTErmsETS()[0];
            DEBUG_LOG("number of rows for node ID %zu: %zu\n", id, sizeOfTermsETS());
            for (size_t t = 1; t < sizeOfTermsETS(); ++t) {
              expr = BoolExpr::Or(expr, getTErmsETS()[t]);
              DEBUG_LOG("Intermediate OR expr for node ID %zu: %s\n", id, expr->toString().c_str());
            }
            // Store the resulting expression in the memo table and in the iso map.
            if (isoID != naja::DNL::DNLID_MAX) {
                auto result = iso2boolExpr_.insert({isoID, expr});
                if (!result.second) {
                    // Another thread inserted concurrently.
                    // Reuse canonical instance (do NOT delete expr; ownership may not be raw).
                    expr = result.first->second;
                }
            }
            setMemoETS(id, expr);
            DEBUG_LOG("Bool expression for node ID %zu: %s\n", id, expr->toString().c_str());
          }
        }
      }
    }
  }

  // 4) return root expression from memo table.
  return getMemoETS(root->nodeID);
}
