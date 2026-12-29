// Copyright 2026 keplertech.io
// SPDX-License-Identifier: Apache-2.0

// On Windows the SystemVerilog parser is read from NajaEDA's DLL, which
// exports the parser's functions but not its constant objects. Those the
// property translation reads are defined here, with the parser's own values.

#include <climits>

#include "slang/ast/ASTVisitor.h"
#include "slang/ast/Lookup.h"
#include "slang/numeric/SVInt.h"

namespace slang {

const logic_t logic_t::x{logic_t::X_VALUE};
const logic_t logic_t::z{logic_t::Z_VALUE};

namespace ast {

const LookupLocation LookupLocation::max{nullptr, UINT_MAX};
const InvalidSymbol InvalidSymbol::Instance;

}  // namespace ast
}  // namespace slang
