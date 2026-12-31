// Copyright 2024-2026 keplertech.io
// SPDX-License-Identifier: Apache-2.0

#include "property/PropertyCheckStrategy.h"

#include <algorithm>
#include <cctype>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <optional>
#include <set>
#include <tuple>
#include <unordered_map>
#include <unordered_set>
#include <utility>

#include "BoolExpr.h"
#include "DnlLifetime.h"
#include "NLDB0.h"
#include "SNLAttributes.h"
#include "SNLBusNet.h"
#include "SNLBusNetBit.h"
#include "SNLBusTerm.h"
#include "SNLBusTermBit.h"
#include "SNLDesign.h"
#include "SNLInstTerm.h"
#include "SNLInstance.h"
#include "SNLRTLInfos.h"
#include "SNLScalarNet.h"
#include "SNLScalarTerm.h"
#include "clocks/SecClockModel.h"
#include "model/SequentialDesignModel.h"
#include "property/BoolExprOps.h"
#include "property/PropertyExpression.h"
#include "property/PropertyWaveform.h"
#include "property/RegisterEvents.h"

namespace KEPLER_FORMAL::SEC {

namespace {

using namespace PropertyLogic;
using naja::NL::NLDB0;
using naja::NL::NLName;
using naja::NL::SNLDesign;
using naja::NL::SNLInstance;

// Synthetic keys, next to the boundary (bit 62) and X-constant (bit 61) tags
// of the extracted model.
constexpr uint64_t kPropertyStateTag = uint64_t{1} << 60;
constexpr uint64_t kPropertyOutputTag = uint64_t{1} << 59;
constexpr uint64_t kPropertyInitialTag = uint64_t{1} << 58;
// One state bit per reset cycle keeps the reset sequence trivially correct.
constexpr size_t kMaxResetCycles = 4096;
// Display name of the free value a register without initial value starts at.
constexpr const char* kInitialValuePrefix = "__kepler_initial(";
// Display name of the free value a clock takes in the next step.
constexpr const char* kClockNextPrefix = "__kepler_clock_next(";
// The same for a clock that no reset window drives.
constexpr const char* kFreeClockNextPrefix = "__kepler_free_clock_next(";

SignalKey propertyStateKey(size_t index) {
  return {{kPropertyStateTag, static_cast<uint64_t>(index)}, {0}};
}

SignalKey propertyOutputKey(size_t index) {
  return {{kPropertyOutputTag, static_cast<uint64_t>(index)}, {0}};
}

SignalKey propertyInitialKey(size_t index) {
  return {{kPropertyInitialTag, static_cast<uint64_t>(index)}, {0}};
}

struct PropertySite {
  // Top-relative path in the boundary path syntax, and its readable form.
  std::string path;
  std::string displayName;
  SNLInstance* instance = nullptr;
  PropertyKind kind = PropertyKind::Assert;
  // "file:line" of the property, empty when the frontend recorded none.
  std::string source;
  // Number of DATA bits.
  size_t width = 0;
  // No property: the frontend left the first DATA bit without a driver and
  // the translator gives its value.
  bool defines = false;
};

std::string escapePathComponent(const std::string& name) {
  std::string escaped;
  escaped.reserve(name.size());
  for (const char character : name) {
    if (character == '\\' || character == '/') {
      escaped += '\\';
    }
    escaped += character;
  }
  return escaped;
}

bool containsProperties(const SNLDesign* design,
                        std::unordered_map<const SNLDesign*, bool>& memo) {
  if (const auto found = memo.find(design); found != memo.end()) {
    return found->second;
  }
  memo.emplace(design, false);
  bool result = false;
  for (const auto* instance : design->getInstances()) {
    const auto* model = instance->getModel();
    if (NLDB0::isFormalProperty(model) ||
        (!model->isLeaf() && containsProperties(model, memo))) {
      result = true;
      break;
    }
  }
  memo[design] = result;
  return result;
}

bool isDriver(const naja::NL::SNLNetComponent* component) {
  const auto direction = component->getDirection();
  if (dynamic_cast<const SNLInstTerm*>(component) != nullptr) {
    return direction != SNLTerm::Direction::Input;
  }
  return direction != SNLTerm::Direction::Output;
}

// Marks the input port that drives a free signal, so that a later check of
// the same design, from any top, knows it again. Its value is the path of the
// signal, which the port cannot always have as its name.
const char* const kFreeSignalMark = "kepler_formal_free_signal";

// Gives the bits `bits` of `net`, a signal of `design`, an input port as their
// driver and brings that port up through every instance of the design, to
// the top of each hierarchy that holds it: whichever module a check starts
// from has one input for each place where the design stands below it. `path`
// is the path of the signal from `design`.
void driveFromAbove(SNLDesign* design,
                    const naja::NL::SNLNet* net,
                    const std::vector<SNLBitNet*>& bits,
                    const std::string& path) {
  using naja::NL::SNLBusNet;
  using naja::NL::SNLScalarNet;
  using naja::NL::SNLScalarTerm;
  std::string termName = path;
  while (design->getTerm(NLName(termName)) != nullptr) {
    termName += "_";
  }
  const auto* bus = dynamic_cast<const SNLBusNet*>(net);
  SNLBusTerm* busTerm =
      bus != nullptr ? SNLBusTerm::create(design, SNLTerm::Direction::Input,
                                          bus->getMSB(), bus->getLSB(),
                                          NLName(termName))
                     : nullptr;
  SNLScalarTerm* scalarTerm =
      bus != nullptr ? nullptr
                     : SNLScalarTerm::create(design, SNLTerm::Direction::Input,
                                             NLName(termName));
  naja::NL::SNLAttributes::addAttribute(
      busTerm != nullptr ? static_cast<SNLTerm*>(busTerm) : scalarTerm,
      naja::NL::SNLAttribute(NLName(kFreeSignalMark),
                             naja::NL::SNLAttributeValue(path)));
  const auto termOf = [&](const SNLBitNet* bit) -> naja::NL::SNLBitTerm* {
    if (busTerm == nullptr) {
      return scalarTerm;
    }
    return busTerm->getBit(static_cast<const SNLBusNetBit*>(bit)->getBit());
  };
  for (auto* bit : bits) {
    termOf(bit)->setNet(bit);
  }
  for (auto* instance : design->getSlaveInstances()) {
    auto* parent = instance->getDesign();
    const std::string above =
        (instance->isUnnamed() ? "#" + std::to_string(instance->getID())
                               : instance->getName().getString()) +
        "." + path;
    std::string wireName = above;
    while (parent->getNet(NLName(wireName)) != nullptr) {
      wireName += "_";
    }
    SNLBusNet* busWire =
        bus != nullptr ? SNLBusNet::create(parent, bus->getMSB(),
                                           bus->getLSB(), NLName(wireName))
                       : nullptr;
    SNLScalarNet* scalarWire =
        bus != nullptr ? nullptr
                       : SNLScalarNet::create(parent, NLName(wireName));
    std::vector<SNLBitNet*> wires;
    for (auto* bit : bits) {
      SNLBitNet* wire = scalarWire;
      if (busWire != nullptr) {
        wire = busWire->getBit(static_cast<const SNLBusNetBit*>(bit)->getBit());
      }
      instance->getInstTerm(termOf(bit))->setNet(wire);
      wires.push_back(wire);
    }
    driveFromAbove(parent,
                   busWire != nullptr
                       ? static_cast<const naja::NL::SNLNet*>(busWire)
                       : scalarWire,
                   wires, above);
  }
}

// A signal with several drivers has no value in this model. A property that
// reads one is refused alone: its pin gets a net of its own behind an
// assignment, so that the design is modelled and the logic behind the
// property tells the reason.
void isolateSharedSignals(const std::vector<PropertySite>& sites) {
  for (const auto& site : sites) {
    for (auto* pin : site.instance->getInstTerms()) {
      auto* net = pin->getNet();
      if (pin->getDirection() != SNLTerm::Direction::Input || net == nullptr ||
          net->isConstant()) {
        continue;
      }
      size_t drivers = 0;
      for (const auto* component : net->getComponents()) {
        drivers += isDriver(component) ? 1 : 0;
      }
      if (drivers < 2) {
        continue;
      }
      auto* design = site.instance->getDesign();
      auto* own = SNLScalarNet::create(design);
      auto* assign = SNLInstance::create(design, NLDB0::getAssign());
      assign->getInstTerm(NLDB0::getAssignInput())->setNet(net);
      assign->getInstTerm(NLDB0::getAssignOutput())->setNet(own);
      pin->setNet(own);
    }
  }
}

// A signal that nothing drives and that a property reads, itself or through
// the logic of the design, has the value that its declaration gives it:
// `declared` tells it for a net, a port or a module. One with an unknown
// value is a free value, as in a checker that declares a variable only to
// constrain it with assumptions: it becomes an input of the top. So does
// an input port that an instance leaves open, and each output of a module
// without a body. One that keeps a value becomes that constant. One whose
// declaration tells nothing is free when a property reads it, and is left
// as it is behind logic. Returns these inputs with the path of their signal,
// those of an earlier check included.
std::vector<std::pair<std::string, std::string>> freeUndrivenSignals(
    SNLDesign* top,
    const std::vector<PropertySite>& sites,
    const std::function<TranslatedProperty(const naja::NL::NLObject*)>& declared) {
  using Undriven = TranslatedProperty::Undriven;
  using naja::NL::SNLBitTerm;
  using naja::NL::SNLBusTermBit;
  const auto wholeOf = [](const SNLBitNet* bit) -> const naja::NL::SNLNet* {
    if (const auto* busBit = dynamic_cast<const SNLBusNetBit*>(bit)) {
      return busBit->getBus();
    }
    return bit;
  };
  const auto nameOf = [](const naja::NL::SNLNet* net) {
    return net->isUnnamed() ? "#" + std::to_string(net->getID())
                            : net->getName().getString();
  };
  // The bits behind the properties, back through the instances that drive
  // them and through the ports of the modules.
  std::vector<SNLBitNet*> open;
  std::unordered_set<const SNLBitNet*> ofProperty;
  for (const auto& site : sites) {
    for (auto* pin : site.instance->getInstTerms()) {
      if (pin->getDirection() == SNLTerm::Direction::Input &&
          pin->getNet() != nullptr) {
        open.push_back(pin->getNet());
        ofProperty.insert(pin->getNet());
      }
    }
  }
  std::unordered_set<const SNLBitNet*> seen;
  std::vector<SNLBitNet*> undriven;
  std::unordered_set<const SNLBitNet*> cut;
  std::vector<SNLInstTerm*> cutPins;
  std::vector<SNLInstTerm*> openPins;
  std::unordered_map<const SNLDesign*, bool> withoutBody;
  while (!open.empty()) {
    SNLBitNet* bit = open.back();
    open.pop_back();
    if (bit->isConstant() || !seen.insert(bit).second) {
      continue;
    }
    bool driven = false;
    for (auto* component : bit->getComponents()) {
      if (!isDriver(component)) {
        continue;
      }
      if (auto* pin = dynamic_cast<SNLInstTerm*>(component)) {
        auto* instance = pin->getInstance();
        auto* model = instance->getModel();
        if (!model->isPrimitive() && model->getInstances().empty()) {
          const auto [known, isNew] = withoutBody.try_emplace(model, false);
          if (isNew) {
            known->second = declared(model).undriven == Undriven::Free;
          }
          if (known->second) {
            cutPins.push_back(pin);
            cut.insert(bit);
            continue;
          }
        }
        driven = true;
        if (!model->isLeaf()) {
          if (auto* inside = pin->getBitTerm()->getNet()) {
            open.push_back(inside);
          }
          continue;
        }
        for (auto* other : instance->getInstTerms()) {
          if (other->getDirection() != SNLTerm::Direction::Output &&
              other->getNet() != nullptr) {
            open.push_back(other->getNet());
          }
        }
        continue;
      }
      driven = true;
      auto* term = static_cast<SNLBitTerm*>(component);
      for (auto* instance : bit->getDesign()->getSlaveInstances()) {
        auto* pin = instance->getInstTerm(term);
        if (pin->getNet() != nullptr) {
          open.push_back(pin->getNet());
        } else if (term->getDirection() == SNLTerm::Direction::Input) {
          openPins.push_back(pin);
        }
      }
    }
    if (!driven) {
      undriven.push_back(bit);
    }
  }
  bool changed = false;
  for (auto* pin : cutPins) {
    pin->setNet(nullptr);
    changed = true;
  }
  // An input port that its instance leaves open gets a signal of its own in
  // the module of the instance, when the port is one with an unknown value.
  std::map<std::pair<SNLInstance*, const SNLTerm*>, std::vector<SNLInstTerm*>> openPorts;
  for (auto* pin : openPins) {
    const SNLTerm* port = pin->getBitTerm();
    if (const auto* busBit = dynamic_cast<const SNLBusTermBit*>(pin->getBitTerm())) {
      port = busBit->getBus();
    }
    openPorts[{pin->getInstance(), port}].push_back(pin);
  }
  for (const auto& [place, pins] : openPorts) {
    const auto& [instance, port] = place;
    if (instance->isUnnamed() || declared(port).undriven != Undriven::Free) {
      continue;
    }
    auto* design = instance->getDesign();
    std::string name =
        instance->getName().getString() + "." + port->getName().getString();
    while (design->getNet(NLName(name)) != nullptr) {
      name += "_";
    }
    const auto* bus = dynamic_cast<const naja::NL::SNLBusTerm*>(port);
    naja::NL::SNLBusNet* wires =
        bus != nullptr ? naja::NL::SNLBusNet::create(design, bus->getMSB(),
                                                     bus->getLSB(), NLName(name))
                       : nullptr;
    SNLBitNet* wire =
        bus != nullptr ? nullptr
                       : naja::NL::SNLScalarNet::create(design, NLName(name));
    for (auto* pin : pins) {
      SNLBitNet* bit = wire;
      if (wires != nullptr) {
        bit = wires->getBit(
            static_cast<const SNLBusTermBit*>(pin->getBitTerm())->getBit());
      }
      pin->setNet(bit);
      undriven.push_back(bit);
      cut.insert(bit);
    }
    changed = true;
  }
  struct Signal {
    SNLDesign* design = nullptr;
    const naja::NL::SNLNet* net = nullptr;
    std::vector<SNLBitNet*> bits;
    bool free = false;
  };
  std::vector<Signal> signals;
  std::unordered_map<const naja::NL::SNLNet*, size_t> signalOf;
  for (auto* bit : undriven) {
    const auto* net = wholeOf(bit);
    const auto [found, added] = signalOf.emplace(net, signals.size());
    if (added) {
      signals.push_back({bit->getDesign(), net, {}, false});
    }
    signals[found->second].bits.push_back(bit);
    signals[found->second].free = signals[found->second].free ||
                                  cut.find(bit) != cut.end();
  }
  for (const auto& signal : signals) {
    const TranslatedProperty value =
        signal.free ? TranslatedProperty{} : declared(signal.net);
    std::vector<SNLBitNet*> free;
    for (auto* bit : signal.bits) {
      size_t place = 0;
      if (const auto* busBit = dynamic_cast<const SNLBusNetBit*>(bit)) {
        const auto* bus = busBit->getBus();
        place = static_cast<size_t>(
            std::abs(static_cast<long>(busBit->getBit()) - bus->getLSB()));
      }
      if (signal.free || value.undriven == Undriven::Free ||
          (ofProperty.find(bit) != ofProperty.end() &&
           (value.undriven == Undriven::NotKnown ||
            place >= value.constant.size()))) {
        free.push_back(bit);
      } else if (value.undriven == Undriven::Constant &&
                 place < value.constant.size()) {
        bit->setType(value.constant[place] ? naja::NL::SNLNet::Type::Assign1
                                           : naja::NL::SNLNet::Type::Assign0);
        changed = true;
      }
    }
    if (!free.empty()) {
      driveFromAbove(signal.design, signal.net, free, nameOf(signal.net));
      changed = true;
    }
  }
  if (changed) {
    // The netlist changed under any view of it built earlier.
    destroyDnl();
  }
  std::vector<std::pair<std::string, std::string>> topInputs;
  for (auto* term : top->getTerms()) {
    for (const auto& attribute : naja::NL::SNLAttributes::getAttributes(term)) {
      if (attribute.getName().getString() == kFreeSignalMark) {
        topInputs.emplace_back(term->getName().getString(),
                               attribute.getValue().getString());
      }
    }
  }
  return topInputs;
}

PropertyKind toPropertyKind(NLDB0::FormalProperty::Kind kind) {
  switch (kind) {
    case NLDB0::FormalProperty::Kind::Assert:
      return PropertyKind::Assert;
    case NLDB0::FormalProperty::Kind::Assume:
      return PropertyKind::Assume;
    case NLDB0::FormalProperty::Kind::Cover:
      return PropertyKind::Cover;
    case NLDB0::FormalProperty::Kind::Define:
      // A definition that cannot be made is like an assumption that is not
      // applied: the signal keeps any value.
      return PropertyKind::Assume;
  }
  return PropertyKind::Assert;  // LCOV_EXCL_LINE
}

void collectProperties(SNLDesign* design,
                       const std::string& pathPrefix,
                       const std::string& namePrefix,
                       std::unordered_map<const SNLDesign*, bool>& memo,
                       std::vector<PropertySite>& sites,
                       std::vector<std::string>& unaddressable) {
  for (auto* instance : design->getInstances()) {
    auto* model = instance->getModel();
    const bool isProperty = NLDB0::isFormalProperty(model);
    if (!isProperty && (model->isLeaf() || !containsProperties(model, memo))) {
      continue;
    }
    if (!isProperty) {
      if (instance->isUnnamed()) {
        unaddressable.push_back(namePrefix + "<unnamed instance of " +
                                model->getName().getString() + ">");
        continue;
      }
      const auto name = instance->getName().getString();
      collectProperties(model, pathPrefix + escapePathComponent(name) + "/",
                        namePrefix + name + "/", memo, sites, unaddressable);
      continue;
    }

    PropertySite site;
    site.instance = instance;
    const auto kind = NLDB0::getFormalProperty(instance).kind;
    site.kind = toPropertyKind(kind);
    site.defines = kind == NLDB0::FormalProperty::Kind::Define;
    site.width = NLDB0::getFormalPropertyWidth(instance);
    uint32_t line = 0;
    if (const auto* infos = instance->getRTLInfos();
        infos != nullptr && infos->hasSourceLoc()) {
      const auto& location = *infos->getSourceLoc();
      line = location.line;
      site.source = location.file.getString() + ":" + std::to_string(line);
    }
    if (instance->isUnnamed()) {
      // An assertion without a label has no name to report or to select it
      // by: name it after its kind and line, once for the whole module.
      const std::string base =
          std::string(propertyKindName(site.kind)) + "_line" + std::to_string(line);
      std::string candidate = base;
      for (size_t suffix = 1; design->getInstance(NLName(candidate)) != nullptr;
           ++suffix) {
        candidate = base + "_" + std::to_string(suffix);
      }
      instance->setName(NLName(candidate));
    }
    const auto name = instance->getName().getString();
    site.path = pathPrefix + escapePathComponent(name);
    site.displayName = namePrefix + name;
    sites.push_back(std::move(site));
  }
}

struct MonitorState {
  SignalKey key;
  size_t var = 0;
  BoolExpr* next = nullptr;
  std::string displayName;
};

struct PreparedProperty {
  PropertyResult result;
  bool usable = false;
  // A definition that was made: it has no result of its own.
  bool defines = false;
  // Assert and assume: 1 in a step where a violation is detected.
  // Cover: 1 in a step where the cover is hit.
  BoolExpr* signal = nullptr;
  // Attempts in progress: cleared while the property is not active.
  std::vector<MonitorState> monitor;
  // An assertion that is an implication: 1 in a step where its left side
  // matches, and the bits that follow those matches. `vacuity` says what a
  // left side that never matches means for the property.
  BoolExpr* trigger = nullptr;
  std::vector<MonitorState> triggerMonitor;
  const char* vacuity = "";
  // An assertion or a cover with a disable condition: 1 in a step where it
  // is checked.
  BoolExpr* enabled = nullptr;
  // Past values the property reads: these registers always run.
  std::vector<MonitorState> history;
  // Liveness part, already restricted to the steps where the property is
  // active.
  std::vector<PropertyObligation> obligations;
  // The nets the property reads, for a waveform.
  std::vector<WaveformSignal> signals;
  // Sampled on the falling clock edge.
  bool falling = false;
  // Reads every value one step after the model has it: its verdict for a
  // step comes in the next step.
  bool delayed = false;
  // Reads a value of the next tick of the global clock, which is a value of
  // the step where its verdict comes.
  bool readsNext = false;
  // Reads its values at the ticks of a global clock that does not tick in
  // every step: its verdict for a tick comes at the next one.
  bool held = false;
  // The reset window as the property sees it.
  BoolExpr* inReset = nullptr;
  // Of a statement of an initial procedure in a run with a reset window: it
  // is checked from the start state on, through the window.
  bool fromStart = false;
  // A liveness assumption in another form than the two that the tableau of
  // the liveness check takes: its term, its leaves and its disable condition,
  // to be read in one property with each liveness claim.
  bool joined = false;
  PropertyTerm term;
  std::vector<BoolExpr*> leaves;
  BoolExpr* disable = nullptr;
};

// The term (name operand...).
PropertyTerm listTerm(const std::string& name,
                      std::vector<PropertyTerm> operands) {
  PropertyTerm term;
  term.items.emplace_back();
  term.items.back().isAtom = true;
  term.items.back().atom = name;
  for (auto& operand : operands) {
    term.items.push_back(std::move(operand));
  }
  return term;
}

// The term that reads leaf `index`.
PropertyTerm leafTerm(size_t index) {
  PropertyTerm number;
  number.isAtom = true;
  number.atom = std::to_string(index);
  return listTerm("leaf", {std::move(number)});
}

// Moves every leaf of the term `offset` places up, for a list of leaves that
// begins with those of other terms.
void shiftLeaves(PropertyTerm& term, size_t offset) {
  if (term.op() == "leaf" && term.items.size() == 2 && term.items[1].isAtom) {
    term.items[1].atom = std::to_string(std::stoul(term.items[1].atom) + offset);
    return;
  }
  for (auto& item : term.items) {
    shiftLeaves(item, offset);
  }
}

// Every state bit of a checked model has an initial value: the engines then
// start from that one state and assume nothing about the first step.
void addState(SequentialDesignModel& model,
              const MonitorState& state,
              bool initialValue) {
  model.stateBits.push_back(state.key);
  model.inputVarByKey[state.key] = state.var;
  model.displayNameByKey[state.key] = state.displayName;
  model.nextStateExprByStateKey[state.key] = state.next;
  model.initialStateValueByKey[state.key] = initialValue;
}

// Whether the design state runs on more than one clock, so that one step of
// the model cannot be one cycle of a single clock.
bool needsSeveralClocks(const SequentialDesignModel& model) {
  // State that reads another clock domain is left out of a model of one
  // clock. So is state that reads a latch in another phase than the one it is
  // modelled for, and a memory written on both edges: a property that depends
  // on it is checked again. The clocks tell the two apart.
  for (const auto& [key, skip] : model.connectivitySkipInfoByKey) {
    if (!model.hasStateOfBothPhases() &&
        skip.origin == ConnectivitySkipOrigin::MultiClockDomain) {
      return true;
    }
  }
  std::set<size_t> clockInputs;
  std::set<BoolExpr*> otherClocks;
  for (const auto& [key, event] : model.clockEventByStateKey) {
    const auto var = model.inputVarByKey.find(event.domain);
    if (var == model.inputVarByKey.end()) {
      return false;  // LCOV_EXCL_LINE
    }
    clockInputs.insert(var->second);
  }
  for (const auto& domain : model.skippedStateClockDomains) {
    if (const auto var = model.inputVarByKey.find(domain);
        var != model.inputVarByKey.end()) {
      clockInputs.insert(var->second);
    }
  }
  // A memory is state on the clock that writes it.
  if (model.memoryClockUnknown) {
    return true;
  }
  for (const auto& domain : model.memoryClockDomains) {
    const auto var = model.inputVarByKey.find(domain);
    if (var == model.inputVarByKey.end()) {
      return false;  // LCOV_EXCL_LINE
    }
    clockInputs.insert(var->second);
  }
  for (const auto& [key, clock] : model.clockExprByStateKey) {
    if (clock == nullptr) {
      return false;  // LCOV_EXCL_LINE
    }
    if (clock->getOp() != Op::VAR || clockInputs.count(clock->getId()) == 0) {
      otherClocks.insert(clock);
    }
  }
  return clockInputs.size() + otherClocks.size() > 1;
}

// The name of the input a clock expression reads the edge of, when the design
// only opens latches with it. The event control of a property makes it a clock
// (IEEE 1800-2017, 16.5).
std::optional<std::string> latchEnableInput(const SequentialDesignModel& model,
                                            BoolExpr* clock) {
  while (clock != nullptr && clock->getOp() == Op::NOT) {
    clock = clock->getLeft();
  }
  if (clock == nullptr || clock->getOp() != Op::VAR) {
    return std::nullopt;
  }
  for (const auto& key : model.environmentInputs) {
    const auto var = model.inputVarByKey.find(key);
    const auto name = model.displayNameByKey.find(key);
    if (var != model.inputVarByKey.end() && var->second == clock->getId() &&
        name != model.displayNameByKey.end() &&
        std::find(model.latchEnableInputs.begin(),
                  model.latchEnableInputs.end(),
                  name->second) != model.latchEnableInputs.end()) {
      return name->second;
    }
  }
  return std::nullopt;
}

// The single clock a property may be sampled on: the clock that drives the
// design state. Returns the reason when it is not, and otherwise tells in
// `falling` whether the property is sampled on the falling edge of it.
std::optional<std::string> describeClockProblem(const SequentialDesignModel& model,
                                                BoolExpr* clock,
                                                bool& falling,
                                                bool followsClockLevel) {
  // A latch is read by clock phase, which the values of a step do not keep.
  const char* const kLatches =
      "a property sampled on the falling clock edge is not supported in a "
      "design with latches";
  std::vector<SignalKey> stateDomains;
  for (const auto& [key, event] : model.clockEventByStateKey) {
    if (std::find(stateDomains.begin(), stateDomains.end(), event.domain) ==
        stateDomains.end()) {
      stateDomains.push_back(event.domain);
    }
  }
  // So is a latch on the clock that opens it (arXiv 2004.10655, section
  // III.B), also where the model reads through it.
  for (const auto& domain : model.latchClockDomains) {
    if (std::find(stateDomains.begin(), stateDomains.end(), domain) ==
        stateDomains.end()) {
      stateDomains.push_back(domain);
    }
  }
  // A memory is state on the clock that writes it.
  if (model.memoryClockUnknown) {
    return "the design has a memory written on a clock that is not a clock "
           "input";
  }
  for (const auto& domain : model.memoryClockDomains) {
    if (std::find(stateDomains.begin(), stateDomains.end(), domain) ==
        stateDomains.end()) {
      stateDomains.push_back(domain);
    }
  }
  if (clock == nullptr) {
    // No clock: an assertion of a block that follows its inputs, read in
    // every step. A step holds the values that one clock edge samples. They
    // are all the values of a clock period only when the whole state changes
    // on that edge.
    bool rising = false;
    bool fallingState = false;
    for (const auto& [key, event] : model.clockEventByStateKey) {
      (event.phase == ClockPhase::Neg ? fallingState : rising) = true;
    }
    // A word of a memory is state on the edge that writes it, and a register
    // whose clear reads the clock changes at both edges (IEEE 1800-2017,
    // 9.4.2).
    for (const auto& [key, event] : model.memoryClockEventByKey) {
      (event.phase == ClockPhase::Neg ? fallingState : rising) = true;
    }
    if (model.hasLatches || (rising && fallingState) || followsClockLevel) {
      return "an assertion of a block without a clock is not supported in a "
             "design with latches or with state on both clock edges";
    }
    const std::set<BoolExpr*> otherClocks(model.unclassifiedClocks.begin(),
                                          model.unclassifiedClocks.end());
    return stateDomains.size() + otherClocks.size() > 1
               ? std::optional<std::string>(
                     "the design has state in more than one clock domain")
               : std::nullopt;
  }
  // A register without a clock event runs in every step of the model: right
  // only when it has the very clock of the property.
  for (BoolExpr* registerClock : model.unclassifiedClocks) {
    if (registerClock != clock) {
      return "the design has state on a clock that is not the property clock "
             "or that is also read as data";
    }
  }
  bool inverted = false;
  while (clock->getOp() == Op::NOT) {
    clock = clock->getLeft();
    inverted = !inverted;
  }
  if (clock->getOp() != Op::VAR || clock == constTrue() || clock == constFalse()) {
    return "the property clock is not a plain clock signal";
  }
  const auto carrier = std::find_if(
      model.clockCarrierClasses.begin(), model.clockCarrierClasses.end(),
      [&](const ClockCarrierClass& candidate) {
        return candidate.varID == clock->getId();
      });
  if (carrier == model.clockCarrierClasses.end()) {
    // A clock input that only writes memories: a step is a cycle of it.
    const bool memoryClock =
        !inverted && !stateDomains.empty() &&
        std::all_of(stateDomains.begin(), stateDomains.end(),
                    [&](const SignalKey& domain) {
                      const auto var = model.inputVarByKey.find(domain);
                      return var != model.inputVarByKey.end() &&
                             var->second == clock->getId();
                    });
    if (stateDomains.empty() || memoryClock) {
      // No clocked state: every step is a tick of whatever clock is named.
      return inverted && model.hasLatches ? std::optional<std::string>(kLatches)
                                          : std::nullopt;
    }
    return "the property clock is not the clock of the design state";
  }
  falling = (carrier->phase == ClockPhase::Neg) != inverted;
  if (falling && model.hasLatches) {
    return kLatches;
  }
  for (const auto& domain : stateDomains) {
    if (domain != carrier->domain) {
      return "the design has state in another clock domain than the property "
             "clock";
    }
  }
  return std::nullopt;
}

std::string joinReasons(const std::vector<std::string>& reasons) {
  std::string joined;
  for (const auto& reason : reasons) {
    if (!joined.empty()) {
      joined += "; ";
    }
    joined += reason;
  }
  return joined;
}

// The equivalence engines report a trace as text: an "Input trace:" block with
// one "  cycle <n>: name=value, ..." line per step. Rewrite it for a property:
// reset cycles are labelled as such, later cycles count from the first one
// after reset, clocks are dropped, and the free initial value of a register
// is shown once, in the first step.
// With several clocks, `clocks` names the clock inputs: a cycle of the trace
// is then a step of the model, and a clock is shown by its level in each
// step, the one its edges take it to. The free value a clock takes in the
// next step is not shown. An input of `heldNames` shows the value that it has
// since the last falling edge of the one clock, which starts low.
std::string formatInputTrace(const std::string& reason,
                             size_t resetCycles,
                             const std::vector<std::string>& hiddenNames,
                             const std::vector<std::string>& clocks = {},
                             const std::vector<std::string>* heldNames = nullptr) {
  const auto begin = reason.find("Input trace:");
  if (begin == std::string::npos) {
    return "No input trace is available.";
  }
  const auto end = reason.find("Observed output mismatches", begin);
  const std::string block = reason.substr(
      begin, end == std::string::npos ? std::string::npos : end - begin);

  // Level of each clock by step: in the reset window the clocks rise at the
  // end of the even steps and fall at the end of the odd ones, and they start
  // low; after it a clock takes the value the trace gives it. A clock that only
  // properties read takes the value of the trace in the window too.
  std::map<std::string, std::map<size_t, std::string>> levels;
  size_t lastCycle = 0;
  bool anyCycle = false;
  if (!clocks.empty()) {
    size_t position = 0;
    while (position < block.size()) {
      auto lineEnd = block.find('\n', position);
      if (lineEnd == std::string::npos) {
        lineEnd = block.size();
      }
      const std::string line = block.substr(position, lineEnd - position);
      position = lineEnd + 1;
      const std::string prefix = "  cycle ";
      const auto colon = line.find(':');
      if (line.compare(0, prefix.size(), prefix) != 0 ||
          colon == std::string::npos) {
        continue;
      }
      size_t cycle = 0;
      try {
        cycle = static_cast<size_t>(
            std::stoull(line.substr(prefix.size(), colon - prefix.size())));
      } catch (const std::exception&) {
        continue;
      }
      lastCycle = anyCycle ? std::max(lastCycle, cycle) : cycle;
      anyCycle = true;
      for (const auto& clock : clocks) {
        if (resetCycles != 0 || heldNames != nullptr) {
          levels[clock][0] = "0";
        }
        if (cycle < resetCycles) {
          levels[clock][cycle + 1] = cycle % 2 == 0 ? "1" : "0";
        }
        for (const std::string& lead :
             {std::string(kClockNextPrefix), std::string(kFreeClockNextPrefix),
              std::string(kInitialValuePrefix)}) {
          const std::string token = lead + clock + ")=";
          const auto at = line.find(token, colon);
          if (at == std::string::npos || at + token.size() >= line.size()) {
            continue;
          }
          const std::string value = line.substr(at + token.size(), 1);
          if ((lead == kClockNextPrefix && cycle >= resetCycles) ||
              lead == kFreeClockNextPrefix) {
            levels[clock][cycle + 1] = value;
          } else if (lead == kInitialValuePrefix && cycle == 0) {
            levels[clock][0] = value;
          }
        }
      }
    }
  }
  const auto clockLevels = [&](size_t cycle) {
    std::string shown;
    for (const auto& clock : clocks) {
      const auto& byStep = levels[clock];
      if (const auto found = byStep.find(cycle); found != byStep.end()) {
        shown += (shown.empty() ? " " : ", ") + clock + "=" + found->second;
      }
    }
    return shown;
  };

  std::string formatted;
  if (!clocks.empty()) {
    formatted +=
        "With several clocks a cycle is a step between two changes of the "
        "clocks: a clock edge at the end of a cycle samples it, and the "
        "registers on that clock show their new values in the next cycle.\n";
  }
  std::map<std::string, std::string> held;
  size_t position = 0;
  while (position < block.size()) {
    auto lineEnd = block.find('\n', position);
    if (lineEnd == std::string::npos) {
      lineEnd = block.size();
    }
    const std::string line = block.substr(position, lineEnd - position);
    position = lineEnd + 1;

    const std::string prefix = "  cycle ";
    const auto colon = line.find(':');
    if (line.compare(0, prefix.size(), prefix) != 0 ||
        colon == std::string::npos) {
      if (!line.empty()) {
        formatted += line + "\n";
      }
      continue;
    }
    size_t cycle = 0;
    try {
      cycle = static_cast<size_t>(
          std::stoull(line.substr(prefix.size(), colon - prefix.size())));
    } catch (const std::exception&) {
      formatted += line + "\n";
      continue;
    }
    bool takesInputs = heldNames != nullptr;
    if (takesInputs && cycle != 0) {
      auto& byStep = levels[clocks.front()];
      takesInputs = byStep[cycle - 1] == "1" && byStep[cycle] == "0";
    }
    if (takesInputs) {
      held.clear();
    }
    std::string values;
    size_t tokenStart = colon + 1;
    while (tokenStart < line.size()) {
      auto tokenEnd = line.find(", ", tokenStart);
      if (tokenEnd == std::string::npos) {
        tokenEnd = line.size();
      }
      std::string token = line.substr(tokenStart, tokenEnd - tokenStart);
      tokenStart = tokenEnd + 2;
      while (!token.empty() && token.front() == ' ') {
        token.erase(token.begin());
      }
      const std::string name = token.substr(0, token.rfind('='));
      const bool isInitial = name.rfind(kInitialValuePrefix, 0) == 0;
      const bool isClock =
          name.rfind(kClockNextPrefix, 0) == 0 ||
          name.rfind(kFreeClockNextPrefix, 0) == 0 ||
          (isInitial &&
           std::find(clocks.begin(), clocks.end(),
                     name.substr(std::string(kInitialValuePrefix).size(),
                                 name.size() -
                                     std::string(kInitialValuePrefix).size() -
                                     1)) != clocks.end());
      if (token.empty() || isClock || (isInitial && cycle != 0) ||
          std::find(hiddenNames.begin(), hiddenNames.end(), name) !=
              hiddenNames.end()) {
        continue;
      }
      if (heldNames != nullptr &&
          std::find(heldNames->begin(), heldNames->end(), name) !=
              heldNames->end()) {
        if (takesInputs) {
          held.emplace(name, token);
        }
        const auto value = held.find(name);
        if (value == held.end()) {
          continue;  // LCOV_EXCL_LINE
        }
        token = value->second;
      }
      if (isInitial) {
        // "__kepler_initial(reg)=1" reads better as "initial reg=1".
        const size_t open = std::string(kInitialValuePrefix).size();
        const auto close = token.rfind(')');
        if (close != std::string::npos && close > open) {
          token = "initial " + token.substr(open, close - open) +
                  token.substr(close + 1);
        }
      }
      values += (values.empty() ? " " : ", ") + token;
    }
    if (!clocks.empty()) {
      const std::string shown = clockLevels(cycle);
      values = shown + (values.empty() || shown.empty() ? "" : ",") + values;
    }
    formatted += cycle < resetCycles
                     ? "  reset cycle " + std::to_string(cycle) + ":"
                     : "  cycle " + std::to_string(cycle - resetCycles) + ":";
    formatted += values + "\n";
  }
  if (!clocks.empty() && anyCycle) {
    // The edges that end the last cycle.
    const size_t next = lastCycle + 1;
    formatted += (next < resetCycles
                      ? "  reset cycle " + std::to_string(next)
                      : "  cycle " + std::to_string(next - resetCycles)) +
                 " (clocks only):" + clockLevels(next) + "\n";
  }
  while (!formatted.empty() && formatted.back() == '\n') {
    formatted.pop_back();
  }
  return formatted;
}

// The first cycle of the engines' input trace in which input `name` is 1.
std::optional<size_t> firstCycleWith(const std::string& reason,
                                     const std::string& name) {
  const std::string prefix = "  cycle ";
  size_t position = reason.find("Input trace:");
  while (position != std::string::npos && position < reason.size()) {
    auto lineEnd = reason.find('\n', position);
    if (lineEnd == std::string::npos) {
      lineEnd = reason.size();
    }
    const std::string line = reason.substr(position, lineEnd - position);
    position = lineEnd + 1;
    const auto colon = line.find(':');
    if (line.compare(0, prefix.size(), prefix) != 0 ||
        colon == std::string::npos) {
      continue;
    }
    const auto token = line.find(" " + name + "=1", colon);
    if (token == std::string::npos) {
      continue;
    }
    const auto tokenEnd = token + name.size() + 3;
    if (tokenEnd != line.size() && line[tokenEnd] != ',') {
      continue;  // LCOV_EXCL_LINE
    }
    try {
      return static_cast<size_t>(
          std::stoull(line.substr(prefix.size(), colon - prefix.size())));
    } catch (const std::exception&) {  // LCOV_EXCL_LINE
      return std::nullopt;  // LCOV_EXCL_LINE
    }
  }
  return std::nullopt;
}

// Finds the registers and inputs of a model that a signal depends on. The
// others take no part in any value of it.
class ConeFinder {
 public:
  // Positions in the registers and in the inputs of the model, ascending.
  struct Cone {
    std::vector<size_t> states;
    std::vector<size_t> inputs;
  };

  explicit ConeFinder(const SequentialDesignModel& model) : model_(model) {
    for (size_t i = 0; i < model.stateBits.size(); ++i) {
      stateByVar_.emplace(model.inputVarByKey.at(model.stateBits[i]), i);
    }
    for (size_t i = 0; i < model.environmentInputs.size(); ++i) {
      inputByVar_.emplace(
          model.inputVarByKey.at(model.environmentInputs[i]), i);
    }
  }

  Cone find(std::vector<const BoolExpr*> roots) const {
    Cone cone;
    std::unordered_set<const BoolExpr*> visited;
    while (!roots.empty()) {
      const BoolExpr* node = roots.back();
      roots.pop_back();
      if (node == nullptr || !visited.insert(node).second) {
        continue;
      }
      if (node->getOp() != Op::VAR) {
        roots.push_back(node->getLeft());
        roots.push_back(node->getRight());
      } else if (const auto state = stateByVar_.find(node->getId());
                 state != stateByVar_.end()) {
        cone.states.push_back(state->second);
        roots.push_back(
            model_.nextStateExprByStateKey.at(model_.stateBits[state->second]));
      } else if (const auto input = inputByVar_.find(node->getId());
                 input != inputByVar_.end()) {
        cone.inputs.push_back(input->second);
      }
    }
    std::sort(cone.states.begin(), cone.states.end());
    std::sort(cone.inputs.begin(), cone.inputs.end());
    return cone;
  }

  // The model with only the cone of `signal`.
  SequentialDesignModel reduce(const BoolExpr* signal) const {
    const Cone cone = find({signal});
    SequentialDesignModel reduced;
    reduced.syntheticVarFloor = model_.syntheticVarFloor;
    for (const size_t input : cone.inputs) {
      const SignalKey& key = model_.environmentInputs[input];
      reduced.environmentInputs.push_back(key);
      reduced.inputVarByKey.emplace(key, model_.inputVarByKey.at(key));
      if (const auto name = model_.displayNameByKey.find(key);
          name != model_.displayNameByKey.end()) {
        reduced.displayNameByKey.emplace(key, name->second);
      }
    }
    reduced.topInputKeys = reduced.environmentInputs;
    for (const size_t state : cone.states) {
      const SignalKey& key = model_.stateBits[state];
      addState(reduced,
               {key, model_.inputVarByKey.at(key),
                model_.nextStateExprByStateKey.at(key),
                model_.displayNameByKey.at(key)},
               model_.initialStateValueByKey.at(key));
    }
    return reduced;
  }

 private:
  const SequentialDesignModel& model_;
  std::unordered_map<size_t, size_t> stateByVar_;
  std::unordered_map<size_t, size_t> inputByVar_;
};

}  // namespace

const char* propertyKindName(PropertyKind kind) {
  switch (kind) {
    case PropertyKind::Assert:
      return "assert";
    case PropertyKind::Assume:
      return "assume";
    case PropertyKind::Cover:
      return "cover";
  }
  return "assert";  // LCOV_EXCL_LINE
}

const char* propertyStatusName(PropertyStatus status) {
  switch (status) {
    case PropertyStatus::Proved:
      return "proved";
    case PropertyStatus::Failed:
      return "failed";
    case PropertyStatus::Covered:
      return "covered";
    case PropertyStatus::Unreachable:
      return "unreachable";
    case PropertyStatus::Assumed:
      return "assumed";
    case PropertyStatus::Inconclusive:
      return "inconclusive";
    case PropertyStatus::Unsupported:
      return "unsupported";
  }
  return "unsupported";  // LCOV_EXCL_LINE
}

size_t PropertyCheckResult::count(PropertyStatus status) const {
  return static_cast<size_t>(std::count_if(
      properties.begin(), properties.end(),
      [status](const PropertyResult& property) {
        return property.status == status;
      }));
}

PropertyCheckStrategy::PropertyCheckStrategy(
    naja::NL::SNLDesign* top,
    PropertyTranslator translator,
    KEPLER_FORMAL::Config::SolverType solverType,
    SecEngine engine,
    SecResetSpec resetSpec)
    : top_(top),
      translator_(std::move(translator)),
      solverType_(solverType),
      engine_(engine),
      resetSpec_(std::move(resetSpec)) {}

PropertyCheckResult PropertyCheckStrategy::run(size_t maxK) const {
  PropertyCheckResult result = check(maxK);
  // Names that differ only by a replaced character or by case still get a
  // file name each, and none takes the name of a file of the run folder.
  std::unordered_set<std::string> taken = {"run.log", "results.json"};
  for (auto& property : result.properties) {
    std::string& fileName = property.fileName;
    for (const char character : property.name) {
      const bool plain =
          std::isalnum(static_cast<unsigned char>(character)) != 0 ||
          character == '_' || character == '-' || character == '.';
      fileName += plain ? character : character == '/' ? '.' : '_';
    }
    const auto folded = [](std::string text) {
      std::transform(text.begin(), text.end(), text.begin(),
                     [](unsigned char character) {
                       return static_cast<char>(std::tolower(character));
                     });
      return text;
    };
    while (!taken.insert(folded(fileName)).second) {
      fileName += "_";
    }
  }
  return result;
}

PropertyCheckResult PropertyCheckStrategy::check(size_t maxK) const {
  // A design on one clock is checked over the model of that clock. A
  // property that reads another clock is checked again over the model of
  // several clocks, with every assumption; when an assumption reads another
  // clock, every property is. First those whose inputs keep their value for a
  // clock period, and then those whose inputs may change in any step.
  std::vector<bool> wanted;
  std::vector<bool> freeInputs;
  bool everyProperty = false;
  PropertyCheckResult result = check(maxK, false, nullptr, &wanted,
                                     &everyProperty, {}, false, &freeInputs);
  for (const bool held : {true, false}) {
    std::vector<bool> only(wanted.size());
    const auto anyOf = [&] {
      for (size_t i = 0; i < wanted.size(); ++i) {
        only[i] = wanted[i] && freeInputs[i] != held;
      }
      return std::find(only.begin(), only.end(), true) != only.end();
    };
    if (!anyOf()) {
      continue;
    }
    const std::vector<bool> asked = only;
    PropertyCheckResult again =
        check(maxK, true, &asked, nullptr, &everyProperty, {}, false,
              held ? &freeInputs : nullptr);
    if (everyProperty) {
      // It has found a second clock.
      return check(maxK, true, nullptr, nullptr, nullptr);
    }
    if (again.error.empty() && !anyOf()) {
      continue;
    }
    if (!again.error.empty()) {
      return again;  // LCOV_EXCL_LINE
    }
    if (again.properties.size() != result.properties.size()) {
      // An end point that a procedure of a checker reads is defined in the
      // model of one clock, where it has no row. In the model of several
      // clocks it is a free input, with a row that says so: the rows of that
      // model are kept, and each property that was not checked again takes
      // its earlier result.
      const size_t first = again.properties.size() - wanted.size();
      for (size_t i = 0; i < wanted.size(); ++i) {
        PropertyResult& row = again.properties[first + i];
        const auto earlier = std::find_if(
            result.properties.begin(), result.properties.end(),
            [&](const PropertyResult& one) { return one.name == row.name; });
        if (!only[i] && earlier != result.properties.end()) {
          row = std::move(*earlier);
        }
      }
      std::swap(result.properties, again.properties);
    } else {
      const size_t first = result.properties.size() - wanted.size();
      for (size_t i = 0; i < wanted.size(); ++i) {
        if (only[i]) {
          result.properties[first + i] = std::move(again.properties[first + i]);
        }
      }
    }
    for (auto& signal : again.freeSignals) {
      if (std::find(result.freeSignals.begin(), result.freeSignals.end(),
                    signal) == result.freeSignals.end()) {
        result.freeSignals.push_back(std::move(signal));
      }
    }
  }
  return result;
}

PropertyCheckResult PropertyCheckStrategy::check(
    size_t maxK,
    bool severalClocksWanted,
    const std::vector<bool>* only,
    std::vector<bool>* wanted,
    bool* everyProperty,
    std::vector<std::string> clockInputs,
    bool delayEvery,
    std::vector<bool>* freeInputs) const {
  // Whether the inputs keep their value for a clock period.
  const bool holdsInputs = wanted == nullptr && freeInputs != nullptr;
  PropertyCheckResult result;
  if (top_ == nullptr) {
    result.error = "no top design";
    return result;
  }
  const bool diag = std::getenv("KEPLER_FPV_DIAG") != nullptr;

  std::vector<PropertySite> sites;
  std::vector<std::string> unaddressable;
  {
    std::unordered_map<const SNLDesign*, bool> memo;
    collectProperties(top_, "", "", memo, sites, unaddressable);
  }
  // The definitions come first: every property and the design read a defined
  // signal through its definition.
  std::stable_partition(sites.begin(), sites.end(),
                        [](const PropertySite& site) { return site.defines; });
  if (wanted != nullptr) {
    wanted->assign(sites.size(), false);
    freeInputs->assign(sites.size(), false);
  }
  for (const auto& name : unaddressable) {
    PropertyResult property;
    property.name = name;
    property.detail =
        "properties below an unnamed instance cannot be addressed";
    result.properties.push_back(std::move(property));
  }
  if (sites.empty()) {
    return result;
  }
  std::map<std::string, std::string> freeSignalOfPort;
  const auto declared = [&](const naja::NL::NLObject* object) {
    PropertyTranslationRequest request;
    request.declaration = object;
    return translator_ ? translator_(request) : TranslatedProperty{};
  };
  for (const auto& [port, path] : freeUndrivenSignals(top_, sites, declared)) {
    result.freeSignals.push_back(path);
    freeSignalOfPort.emplace(port, path);
  }
  isolateSharedSignals(sites);

  // Every captured property is a leaf whose input pins the extraction
  // publishes as observed signals, like a user-selected boundary instance.
  BoundaryPairs pairs;
  pairs.reserve(sites.size());
  for (const auto& site : sites) {
    pairs.emplace_back(site.path, site.path);
  }
  SequentialDesignModel model;
  std::vector<BoundaryPort> ports;
  // Several clocks. One step of the model is then an instant at which any
  // clock may change, and a register takes its next value only in a step
  // that ends with an edge of its own clock: the edge-triggered register of
  // Melham, "Formalizing abstraction mechanisms for hardware verification in
  // higher order logic", Cambridge technical report UCAM-CL-TR-201 (1990),
  // section 3.1.3, whose clock is a signal like any other, over the global
  // tick of Clarke, Kroening and Yorav, "Specifying and Verifying Systems with
  // Multiple Clocks" (ICCD 2003), at which each clock may change or not. With
  // one clock, one step is one cycle of it, as before.
  bool severalClocks = severalClocksWanted;
  try {
    ports = BoundarySelection(top_, pairs, 0).getPorts();
    model =
        SequentialDesignModel::extract(top_, pairs, 0, false, severalClocks,
                                       clockInputs);
    if (!severalClocks && needsSeveralClocks(model)) {
      // The registers of each clock read the values of the step as they are.
      severalClocks = true;
      model = SequentialDesignModel::extract(top_, pairs, 0, false, true,
                                             clockInputs);
    }
  } catch (const std::exception& error) {
    result.error = error.what();
    return result;
  }
  if (model.hasUnsupportedFeatures()) {
    result.error = joinReasons(model.unsupportedReasons);
    return result;
  }

  std::map<std::tuple<size_t, std::string, int32_t>, SignalKey> keyByPin;
  for (const auto& port : ports) {
    keyByPin.emplace(std::make_tuple(port.pairIndex, port.pinName, port.bit),
                     SequentialDesignModel::boundarySignalKey(port));
  }
  const auto pinValue = [&](size_t site, const char* pin, int32_t bit,
                            std::string& problem) -> BoolExpr* {
    const auto key = keyByPin.find(std::make_tuple(site, std::string(pin), bit));
    if (key == keyByPin.end()) {
      problem = std::string("property pin ") + pin + " was not found";
      return nullptr;
    }
    if (const auto expr = model.observedOutputExprByKey.find(key->second);
        expr != model.observedOutputExprByKey.end() && expr->second != nullptr) {
      return expr->second;
    }
    const auto skip = model.connectivitySkipInfoByKey.find(key->second);
    problem = std::string("the logic driving ") + pin +
              (skip == model.connectivitySkipInfoByKey.end()
                   ? " is not modelled"
                   : " is not modelled: " + skip->second.detail);
    return nullptr;
  };

  // The reset sequence and the initial state are part of the checked model, so
  // the engines see an ordinary transition system with one fully defined
  // initial state and no assumption about any step:
  //
  //   step 0 .. N-1   reset ports held active (N = reset cycles)
  //   step N ..       reset ports held inactive; properties are checked
  //
  // A register without an initial value may start anywhere: in step 0 its
  // value is a fresh input.
  size_t nextVar = model.nextSyntheticVarID();
  size_t syntheticStateCount = 0;
  const auto newState = [&](const std::string& displayName, BoolExpr* next) {
    MonitorState state;
    state.key = propertyStateKey(syntheticStateCount++);
    state.var = nextVar++;
    state.next = next;
    state.displayName = displayName;
    return state;
  };

  std::vector<MonitorState> sequenceState;
  sequenceState.push_back(newState("__kepler_started[0]", constTrue()));
  BoolExpr* started = BoolExpr::Var(sequenceState.front().var);
  BoolExpr* inReset = constFalse();
  const size_t resetCycles = resetSpec_.enabled() ? resetSpec_.cycles : 0;
  if (resetCycles > kMaxResetCycles) {
    result.error = "a reset window longer than " +
                   std::to_string(kMaxResetCycles) +
                   " cycles is not supported";
    return result;
  }
  // Steps of the reset window: with several clocks a cycle is two steps, one
  // that ends with the rising edges and one that ends with the falling ones.
  const size_t resetSteps = severalClocks ? 2 * resetCycles : resetCycles;
  // Cycle n after the window is step resetSteps + n, both counted from 0.
  const size_t lastStep =
      maxCycles_ != 0 ? resetSteps + maxCycles_ - 1 : maxK;
  if (resetSteps != 0) {
    // `reached` is 1 from step `cycle` on.
    BoolExpr* reached = started;
    for (size_t cycle = 2; cycle <= resetSteps; ++cycle) {
      sequenceState.push_back(newState(
          "__kepler_reset_stage_" + std::to_string(cycle) + "[0]", reached));
      reached = BoolExpr::Var(sequenceState.back().var);
    }
    inReset = notExpr(reached);
  }
  // 1 in the odd steps of the reset window.
  BoolExpr* resetPhase = constFalse();
  if (severalClocks && resetSteps != 0) {
    sequenceState.push_back(newState("__kepler_reset_phase[0]", nullptr));
    resetPhase = BoolExpr::Var(sequenceState.back().var);
    sequenceState.back().next = andExpr(inReset, notExpr(resetPhase));
  }

  std::unordered_map<size_t, BoolExpr*> replacements;
  std::unordered_set<SignalKey, SignalKeyHash> resetPortKeys;
  for (const auto& port : resetSpec_.ports) {
    if (resetSteps == 0) {
      break;
    }
    const SignalKey* found = nullptr;
    for (const auto& key : model.environmentInputs) {
      const auto name = model.displayNameByKey.find(key);
      if (name != model.displayNameByKey.end() &&
          (name->second == port.name || name->second == port.name + "[0]") &&
          model.inputVarByKey.find(key) != model.inputVarByKey.end()) {
        found = &key;
        break;
      }
    }
    if (found == nullptr) {
      result.error = "reset port `" + port.name +
                     "` was not found among the top-level inputs";
      return result;
    }
    resetPortKeys.insert(*found);
    replacements[model.inputVarByKey.at(*found)] =
        port.activeValue ? inReset : notExpr(inReset);
  }

  struct InitialInput {
    SignalKey key;
    size_t var = 0;
    std::string displayName;
    // Left out of a printed trace.
    bool hidden = false;
  };
  std::vector<InitialInput> initialInputs;
  std::unordered_map<SignalKey, bool, SignalKeyHash> initialValues =
      model.initialStateValueByKey;
  std::unordered_set<size_t> sequenceVars;
  for (const auto& state : sequenceState) {
    sequenceVars.insert(state.var);
  }
  RegisterEvents events(model, replacements, sequenceVars, severalClocks);
  // What carries the one clock. With several clocks each one is a signal, and
  // an input that only gates a clock is a free one.
  const auto runsLikeTheClock = [&](size_t var) {
    return !severalClocks &&
           std::find(model.clockCarrierVarIDs.begin(),
                     model.clockCarrierVarIDs.end(),
                     var) != model.clockCarrierVarIDs.end();
  };
  for (const auto& key : model.stateBits) {
    if (const auto var = model.inputVarByKey.find(key);
        var != model.inputVarByKey.end()) {
      if (const auto value = events.startValue(var->second)) {
        initialValues[key] = *value;
      }
    }
  }
  {
    // A complemented output starts as the inverse of its primary one.
    std::unordered_map<SignalKey, SignalKey, SignalKeyHash> primaryOf;
    for (const auto& relation : model.complementedStateRelations) {
      primaryOf.emplace(relation.complementedKey, relation.primaryKey);
    }
    std::unordered_map<SignalKey, BoolExpr*, SignalKeyHash> freeValueByKey;
    const auto freeValue = [&](const SignalKey& key) {
      if (const auto found = freeValueByKey.find(key);
          found != freeValueByKey.end()) {
        return found->second;
      }
      InitialInput input;
      input.key = propertyInitialKey(initialInputs.size());
      input.var = nextVar++;
      // Prefer the name of the register's output net: the instance behind
      // an RTL register has no source name.
      std::string registerName = "?";
      if (const auto net = model.outputNetNameByKey.find(key);
          net != model.outputNetNameByKey.end() && !net->second.empty()) {
        registerName = net->second;
      } else if (const auto name = model.displayNameByKey.find(key);
                 name != model.displayNameByKey.end()) {
        registerName = name->second;
      }
      input.displayName =
          std::string(kInitialValuePrefix) + registerName + ")";
      BoolExpr* value = BoolExpr::Var(input.var);
      initialInputs.push_back(std::move(input));
      freeValueByKey.emplace(key, value);
      return value;
    };
    for (const auto& key : model.stateBits) {
      const auto var = model.inputVarByKey.find(key);
      if (var == model.inputVarByKey.end() ||
          initialValues.find(key) != initialValues.end()) {
        continue;
      }
      BoolExpr* initial = nullptr;
      if (const auto primary = primaryOf.find(key); primary != primaryOf.end()) {
        if (const auto value = initialValues.find(primary->second);
            value != initialValues.end()) {
          initialValues[key] = !value->second;
          continue;
        }
        initial = notExpr(freeValue(primary->second));
      } else {
        initial = freeValue(key);
      }
      replacements[var->second] =
          orExpr(andExpr(started, BoolExpr::Var(var->second)),
                 andExpr(notExpr(started), initial));
    }
  }
  // The clocks of the model, with several clocks. Each clock input becomes a
  // register whose next value is a free input, so a step may end with any set
  // of edges, simultaneous ones included. In the reset window all clocks run
  // together: they rise at the end of the even steps and fall at the end of
  // the odd ones, so each rises once per reset cycle.
  struct ModelClock {
    SignalKey key;
    size_t level = 0;
    // Value in the step, and in the next step.
    BoolExpr* now = nullptr;
    BoolExpr* next = nullptr;
    std::string name;
    // A clock that only properties read, or an input that may be the clock of
    // a gate: it may change at any step, the reset window included, and it may
    // stop.
    bool free = false;
  };
  std::vector<ModelClock> modelClocks;
  std::unordered_map<size_t, size_t> modelClockByLevel;
  // Adds the top-level input `key` as a clock; returns its index.
  const auto addClock = [&](const SignalKey& key,
                            bool mayStop = false) -> size_t {
    const size_t level = model.inputVarByKey.at(key);
    if (const auto found = modelClockByLevel.find(level);
        found != modelClockByLevel.end()) {
      return found->second;
    }
    ModelClock clock;
    clock.key = key;
    clock.level = level;
    const auto name = model.displayNameByKey.find(key);
    clock.name = name == model.displayNameByKey.end() ? "?" : name->second;
    InitialInput free;
    free.key = propertyInitialKey(initialInputs.size());
    free.var = nextVar++;
    free.displayName =
        (mayStop ? kFreeClockNextPrefix : kClockNextPrefix) +
        clock.name + ")";
    clock.free = mayStop;
    clock.next = clock.free
                     ? BoolExpr::Var(free.var)
                     : orExpr(andExpr(inReset, notExpr(resetPhase)),
                              andExpr(notExpr(inReset), BoolExpr::Var(free.var)));
    initialInputs.push_back(std::move(free));
    clock.now = BoolExpr::Var(level);
    if (!holdsInputs && (resetSteps == 0 || clock.free)) {
      // Without a reset window a clock starts at either value.
      InitialInput start;
      start.key = propertyInitialKey(initialInputs.size());
      start.var = nextVar++;
      start.displayName =
          std::string(kInitialValuePrefix) + clock.name + ")";
      clock.now = orExpr(andExpr(started, clock.now),
                         andExpr(notExpr(started), BoolExpr::Var(start.var)));
      replacements[level] = clock.now;
      initialInputs.push_back(std::move(start));
    }
    modelClocks.push_back(std::move(clock));
    modelClockByLevel.emplace(level, modelClocks.size() - 1);
    return modelClocks.size() - 1;
  };
  // 1 in a step that ends with an edge of the clock.
  const auto clockEdge = [&](size_t index, bool rising) {
    const auto& clock = modelClocks[index];
    return rising ? andExpr(notExpr(clock.now), clock.next)
                  : andExpr(clock.now, notExpr(clock.next));
  };
  // Whether an earlier pass has found that a property names the input as its
  // clock.
  const auto isClockOfAProperty = [&](const std::string& name) {
    return std::find(clockInputs.begin(), clockInputs.end(), name) !=
           clockInputs.end();
  };
  // The state bits of what `events` keeps from one step to the next.
  std::vector<MonitorState> eventState;
  if (severalClocks) {
    for (const auto& [key, event] : model.clockEventByStateKey) {
      addClock(event.domain);
    }
    for (const auto& domain : model.memoryClockDomains) {
      addClock(domain);
    }
    // The clock pins that are not the edge of a known clock.
    std::unordered_set<BoolExpr*> pins;
    for (const auto& [key, clock] : model.clockExprByStateKey) {
      pins.insert(clock);
    }
    for (const auto& [key, writes] : model.writesByMemoryCell) {
      for (const auto& write : writes) {
        if (write.event) {
          addClock(write.event->domain);
        } else {
          pins.insert(write.pin);
        }
      }
    }
    // What the pins read, and the pins that are one signal, also inverted.
    std::set<size_t> gates;
    std::set<size_t> direct;
    for (auto* pin : pins) {
      const auto vars = pin->getSupportVars();
      gates.insert(vars.begin(), vars.end());
      while (pin->getOp() == Op::NOT) {
        pin = pin->getLeft();
      }
      if (pin->getOp() == Op::VAR) {
        direct.insert(pin->getId());
      }
    }
    std::set<size_t> enables;
    for (const auto& [var, latch] : model.latchByVar) {
      const auto vars = latch.active->getSupportVars();
      enables.insert(vars.begin(), vars.end());
    }
    const auto isNamed = [&](const SignalKey& key) {
      const auto name = model.displayNameByKey.find(key);
      return name != model.displayNameByKey.end() &&
             isClockOfAProperty(name->second);
    };
    // A clock input that is also read as data. An input that a property names
    // as its clock is a clock of the design too when the logic of a clock or
    // the enable of a latch reads it.
    const auto addInputs = [&](const auto& mayStop) {
      for (const auto& key : model.environmentInputs) {
        const auto var = model.inputVarByKey.find(key);
        if (var == model.inputVarByKey.end() || resetPortKeys.count(key) != 0) {
          continue;
        }
        if (const std::optional<bool> stops = mayStop(key, var->second)) {
          addClock(key, *stops);
        }
      }
    };
    addInputs([&](const SignalKey& key, size_t var) -> std::optional<bool> {
      if (direct.count(var) != 0) {
        return false;
      }
      return isNamed(key) ? std::optional<bool>(gates.count(var) == 0 &&
                                                enables.count(var) == 0)
                          : std::nullopt;
    });
    // Where the logic of a clock reads no such clock, each input that it reads
    // may be the clock: it can change at the time of an edge of another clock,
    // where the registers of both read the values from before it (IEEE
    // 1800-2017, 4.4 and 9.4.2). An input beside a clock, such as an enable,
    // changes after the clocks as every input does. In the model with held
    // inputs all change after the falling edge only.
    std::set<size_t> alone;
    for (auto* pin : pins) {
      const auto vars = pin->getSupportVars();
      if (!holdsInputs &&
          std::none_of(vars.begin(), vars.end(), [&](size_t var) {
            const auto clock = modelClockByLevel.find(var);
            return clock != modelClockByLevel.end() &&
                   !modelClocks[clock->second].free;
          })) {
        alone.insert(vars.begin(), vars.end());
      }
    }
    addInputs([&](const SignalKey&, size_t var) -> std::optional<bool> {
      return alone.count(var) != 0 ? std::optional<bool>(true) : std::nullopt;
    });
  }
  // An input that keeps its value from one falling edge of the clock to the
  // next: the condition that Melham, "Formalizing Abstraction Mechanisms for
  // Hardware Verification in Higher Order Logic" (1990, section 6.3.5.2), puts
  // on an input of a model with the clock as a signal, to read it at the edges
  // of that clock. It is what the model of one clock gives every input. There
  // a clock period also begins with the clock low, so here the clock starts
  // low. As in the cycles of S. Swords, "cycle-base" (ACL2 community books,
  // centaur/sv/svtv, 2016), all the steps of a period get the same inputs:
  // an input shows a new value in the first step and in the step after a
  // falling edge, and the one that it had in every other step.
  std::vector<MonitorState> heldInputs;
  if (holdsInputs && modelClocks.size() == 1) {
    // 1 in the first step and in the step after a falling edge.
    heldInputs.push_back(
        newState("__kepler_input_step[0]", clockEdge(0, false)));
    BoolExpr* isNew = BoolExpr::Var(heldInputs.front().var);
    for (const auto& key : model.environmentInputs) {
      const auto var = model.inputVarByKey.find(key);
      if (var == model.inputVarByKey.end() ||
          resetPortKeys.count(key) != 0 ||
          modelClockByLevel.count(var->second) != 0) {
        continue;
      }
      MonitorState kept = newState("__kepler_input_held_" +
                                       std::to_string(heldInputs.size() - 1) +
                                       "[0]",
                                   nullptr);
      kept.next = orExpr(andExpr(isNew, BoolExpr::Var(var->second)),
                         andExpr(notExpr(isNew), BoolExpr::Var(kept.var)));
      replacements[var->second] = kept.next;
      heldInputs.push_back(std::move(kept));
    }
  }
  RegisterEvents::Expressions nextLevels;
  for (const auto& clock : modelClocks) {
    nextLevels.emplace(clock.level, clock.next);
  }
  events.setClocks(nextLevels, [&](const std::string& name) {
    eventState.push_back(newState(name, nullptr));
    return eventState.back().var;
  });
  events.show(replacements, started);

  std::unordered_map<BoolExpr*, BoolExpr*> substitutionMemo;
  const auto substitute = [&](BoolExpr* expr) {
    return substituteBoolExprVariableExpressions(expr, replacements,
                                                 substitutionMemo);
  };

  // The registers and memory words that the rising clock edge updates, as the
  // falling edge after it finds them.
  std::unordered_map<size_t, BoolExpr*> valueAfterRisingEdge;
  if (!severalClocks) {
    valueAfterRisingEdge = events.valuesAtFallingEdge(started);
  }
  std::unordered_map<BoolExpr*, BoolExpr*> fallingEdgeMemo;

  // The model value behind a value a property reads, for its clock.
  std::unordered_map<BoolExpr*, BoolExpr*> modelValueOf;
  // With several clocks, a property whose clock is not a clock of the model
  // (an expression, a register, the reset port) reads every value one step
  // late: the edge of its clock is then the change from the value it reads
  // to the value the model has in the step (IEEE 1800-2017, 9.4.2), and what
  // it reads is the value just before that edge (16.5.1). Every value moves
  // by the same step, so the property sees the same trace, one step later.
  bool delayedProperty = false;
  bool wantsDelay = false;
  // A property that reads a value of the next tick of the global clock
  // (IEEE 1800-2017, 16.9.4) is read one tick of that clock late: the
  // standard itself delays its outcome to that tick. Where the global clock
  // ticks in every step, that is one step late. Where it does not, the
  // property is read at the ticks of the global clock, the points of time
  // of the formal semantics (Annex F.3.1): each register of the property
  // moves at those ticks only, and holds the values of the tick before
  // (F.6.3). Set to the ticks of the global clock, as the model has them.
  BoolExpr* heldTicks = nullptr;
  bool heldEndless = false;
  // Those of the assumptions that are read at such ticks.
  BoolExpr* settlingTicks = nullptr;
  std::unordered_map<size_t, BoolExpr*> undelayed;
  std::unordered_map<BoolExpr*, BoolExpr*> undelayMemo;
  // Top-level inputs that clock a property and no register, met for the
  // first time: the model gets them as clocks in a new run.
  std::vector<std::string> moreClockInputs;
  // Inputs that only open latches of the design and clock a property, met for
  // the first time: the same.
  std::vector<std::string> latchClockInputs;
  // The property being translated reads the falling edge of a clock of the
  // design state one step late.
  bool fallingLate = false;
  // The clocks of the model that it waits for, each with the edge, rising or
  // not, and whether it also waits for another event.
  std::set<std::pair<size_t, bool>> edgesOfProperty;
  bool waitsForOther = false;
  // The clock of the registers of a design with one clock. A design that has
  // latches only is read by the clock of each property.
  std::set<size_t> clocksOfDesign;
  for (size_t i = 0; i < modelClocks.size(); ++i) {
    if (!modelClocks[i].free) {
      clocksOfDesign.insert(i);
    }
  }
  if (only != nullptr && clocksOfDesign.size() > 1) {
    // Only here a register behind a latch that makes its clock has shown its
    // clock input: a design on several clocks is checked as a whole.
    *everyProperty = true;
    return result;
  }
  const auto clockOfDesign = [&]() -> std::optional<size_t> {
    if (clocksOfDesign.empty() && model.hasLatches &&
        edgesOfProperty.size() == 1) {
      return edgesOfProperty.begin()->first;
    }
    return clocksOfDesign.size() == 1
               ? std::optional<size_t>(*clocksOfDesign.begin())
               : std::nullopt;
  };
  // Whether the property waits for more than one edge of that clock. A
  // property on both edges reads an input at each of them, with a value of
  // its own (IEEE 1800-2017, 16.5.1).
  const auto waitsElsewhere = [&] {
    return waitsForOther ||
           (!edgesOfProperty.empty() &&
            (edgesOfProperty.size() > 1 ||
             clockOfDesign() != edgesOfProperty.begin()->first));
  };
  // An input that only the logic of a clock has made a clock of the model so
  // far, and that a property names: a clock of the design in the next pass.
  const auto nameClock = [&](size_t index) {
    const auto& clock = modelClocks[index];
    if (clock.free && !isClockOfAProperty(clock.name)) {
      moreClockInputs.push_back(clock.name);
    }
  };
  // With several clocks: the steps that end with a rising edge of `level`.
  const auto clockTick = [&](BoolExpr* level, bool& endless,
                             std::string& tickProblem) -> BoolExpr* {
    if (delayedProperty && heldTicks == nullptr) {
      BoolExpr* now =
          substituteBoolExprVariableExpressions(level, undelayed, undelayMemo);
      // A clock of the model keeps running.
      bool up = true;
      BoolExpr* bare = now;
      while (bare->getOp() == Op::NOT) {
        bare = bare->getLeft();
        up = !up;
      }
      const auto clock = bare->getOp() == Op::VAR
                             ? modelClockByLevel.find(bare->getId())
                             : modelClockByLevel.end();
      endless = clock != modelClockByLevel.end() &&
                !modelClocks[clock->second].free;
      fallingLate = fallingLate || (!up && endless);
      if (clock == modelClockByLevel.end()) {
        waitsForOther = true;
      } else {
        nameClock(clock->second);
        edgesOfProperty.emplace(clock->second, up);
      }
      return andExpr(notExpr(level), now);
    }
    bool rising = true;
    while (level->getOp() == Op::NOT) {
      level = level->getLeft();
      rising = !rising;
    }
    if (const auto raw = modelValueOf.find(level); raw != modelValueOf.end()) {
      level = raw->second;
    }
    while (level->getOp() == Op::NOT) {
      level = level->getLeft();
      rising = !rising;
    }
    if (level->getOp() == Op::VAR) {
      if (const auto clock = modelClockByLevel.find(level->getId());
          clock != modelClockByLevel.end()) {
        nameClock(clock->second);
        endless = !modelClocks[clock->second].free;
        edgesOfProperty.emplace(clock->second, rising);
        return clockEdge(clock->second, rising);
      }
      for (const auto& key : model.environmentInputs) {
        const auto var = model.inputVarByKey.find(key);
        const auto name = model.displayNameByKey.find(key);
        if (var == model.inputVarByKey.end() ||
            var->second != level->getId() ||
            name == model.displayNameByKey.end()) {
          continue;
        }
        if (resetPortKeys.count(key) != 0) {
          wantsDelay = true;
          tickProblem = "a property clock that is a declared reset port";
          return nullptr;
        }
        if (holdsInputs && !modelClocks.empty()) {
          waitsForOther = true;
        } else {
          moreClockInputs.push_back(name->second);
        }
        tickProblem = "a property clock that clocks no register";
        return nullptr;
      }
      for (const auto& carrier : model.clockCarrierClasses) {
        if (carrier.varID == level->getId() &&
            model.inputVarByKey.count(carrier.domain) != 0) {
          endless = true;
          rising = (carrier.phase == ClockPhase::Pos) == rising;
          const size_t clock = addClock(carrier.domain);
          edgesOfProperty.emplace(clock, rising);
          return clockEdge(clock, rising);
        }
      }
    }
    wantsDelay = true;
    tickProblem = "a property clock that is not a clock of the model";
    return nullptr;
  };

  // Whether an assumption sends every property to the model of several clocks,
  // which then reads the one clock of the design as this model does.
  bool wantsEvery = false;
  // Whether an assumption needs inputs that may change in any step.
  bool assumesElsewhere = false;
  std::vector<PreparedProperty> prepared;
  prepared.reserve(sites.size());
  // The values of the definitions made so far, with what their registers
  // take.
  std::vector<BoolExpr*> definitions;
  for (size_t siteIndex = 0; siteIndex < sites.size(); ++siteIndex) {
    const auto& site = sites[siteIndex];
    PreparedProperty property;
    property.result.name = site.displayName;
    property.result.source = site.source;
    property.result.kind = site.kind;
    fallingLate = false;
    edgesOfProperty.clear();
    waitsForOther = false;
    const auto needsFreeInputs = [&] {
      (*freeInputs)[siteIndex] = true;
      assumesElsewhere = assumesElsewhere || site.kind == PropertyKind::Assume;
    };
    const auto unsupported = [&](const std::string& reason) {
      if (holdsInputs && waitsElsewhere()) {
        needsFreeInputs();
      }
      property.result.status = PropertyStatus::Unsupported;
      property.result.detail = reason;
      prepared.push_back(std::move(property));
    };
    if (!translator_) {
      unsupported("no translator is available for this property");
      continue;
    }
    if (only != nullptr && !(*only)[siteIndex] &&
        site.kind != PropertyKind::Assume) {
      // Checked over the model of one clock.
      unsupported("not checked again");
      continue;
    }
    // The property reads another clock than the one of the model: it is
    // checked again over the model of several clocks.
    const auto otherClock = [&](const std::string& reason,
                                bool keepsInputs = false) {
      (*wanted)[siteIndex] = true;
      (*freeInputs)[siteIndex] =
          !keepsInputs && !model.hasStateOfBothPhases();
      wantsEvery = wantsEvery || site.kind == PropertyKind::Assume;
      unsupported(reason);
    };

    // The property reads the design through the same substitution as the
    // design itself.
    PropertyTranslationRequest request;
    request.instance = site.instance;
    wantsDelay = false;
    heldTicks = nullptr;
    // A definition is a part of the model: it is never read late.
    delayedProperty = delayEvery && !site.defines;
    // What a register of a property read at the ticks of the global clock
    // takes: `next` at a tick, and what it has, `kept`, in any other step.
    const auto atTick = [&](BoolExpr* next, BoolExpr* kept) {
      return heldTicks == nullptr || heldTicks == constTrue()
                 ? next
                 : orExpr(andExpr(heldTicks, next),
                          andExpr(notExpr(heldTicks), kept));
    };
    // The value one step before, for a property read one step late: one
    // tick of the global clock before, for one read at those ticks.
    std::unordered_map<BoolExpr*, BoolExpr*> delayedValue;
    const auto delay = [&](BoolExpr* value) -> BoolExpr* {
      if (value == constTrue() || value == constFalse()) {
        return value;
      }
      if (const auto found = delayedValue.find(value);
          found != delayedValue.end()) {
        return found->second;
      }
      MonitorState state = newState("__kepler_property_state_" +
                                        std::to_string(syntheticStateCount) +
                                        "[0]",
                                    value);
      BoolExpr* read = BoolExpr::Var(state.var);
      state.next = atTick(value, read);
      undelayed[state.var] = value;
      property.history.push_back(std::move(state));
      return delayedValue.emplace(value, read).first->second;
    };
    BoolExpr* propertyStarted = started;
    if (severalClocks) {
      request.tick = [&](BoolExpr* level, bool& endless,
                         std::string& tickProblem) -> BoolExpr* {
        if (!delayedProperty || heldTicks == nullptr) {
          return clockTick(level, endless, tickProblem);
        }
        // Read at the ticks of the global clock: whether the tick before
        // ended with the edge, as the model has it. Reading the edge from
        // the values of two ticks would miss the clock that makes them.
        BoolExpr* ticks = clockTick(
            substituteBoolExprVariableExpressions(level, undelayed, undelayMemo),
            endless, tickProblem);
        if (ticks == nullptr) {
          tickProblem += ", in a property that reads a value of the next tick "
                         "of the global clock";
          return nullptr;
        }
        return delay(ticks);
      };
    }
    std::string problem;
    const std::string dataName =
        NLDB0::getFormalPropertyData(site.instance->getModel())
            ->getName()
            .getString();
    // The values as the model has them, before that substitution.
    std::vector<BoolExpr*> modelData;
    for (size_t bit = 0; problem.empty() && bit < site.width; ++bit) {
      BoolExpr* value = pinValue(siteIndex, dataName.c_str(),
                                 static_cast<int32_t>(bit), problem);
      modelData.push_back(value);
      request.data.push_back(value != nullptr ? substitute(value) : nullptr);
      if (value != nullptr) {
        modelValueOf.emplace(request.data.back(), value);
      }
    }
    if (problem.empty()) {
      problem = events.problem(modelData).value_or("");
    }
    if (!problem.empty()) {
      if (model.hasStateOfBothPhases() && wanted != nullptr) {
        // It reads a value that a step of one clock cycle does not give.
        otherClock(problem);
      } else {
        unsupported(problem);
      }
      continue;
    }
    if (waveforms_) {
      // The nets on the data pins, named in the module that holds the
      // property.
      std::string scope = site.displayName.substr(
          0, site.displayName.size() -
                 site.instance->getName().getString().size());
      std::replace(scope.begin(), scope.end(), '/', '.');
      const auto* data = NLDB0::getFormalPropertyData(site.instance->getModel());
      for (size_t bit = 0; bit < site.width; ++bit) {
        const auto* net =
            site.instance
                ->getInstTerm(data->getBit(static_cast<naja::NL::NLID::Bit>(bit)))
                ->getNet();
        if (net == nullptr || net->getName().getString().empty()) {
          continue;
        }
        std::string name = scope + net->getName().getString();
        if (const auto* busBit =
                dynamic_cast<const naja::NL::SNLBusNetBit*>(net)) {
          name += "[" + std::to_string(busBit->getBit()) + "]";
        }
        // A net that carries the clock runs like the clock.
        BoolExpr* value = request.data[bit];
        const bool clock =
            value->getOp() == Op::VAR && runsLikeTheClock(value->getId());
        property.signals.push_back({std::move(name), value, clock});
      }
    }
    // A past value starts free, like a register without initial value, and is
    // sampled in every enabled step: neither reset nor disable stops it.
    request.previous = [&](BoolExpr* bit, BoolExpr* enable) {
      MonitorState state;
      state.key = propertyStateKey(syntheticStateCount);
      state.var = nextVar++;
      state.displayName = "__kepler_property_state_" +
                          std::to_string(syntheticStateCount) + "[0]";
      ++syntheticStateCount;
      InitialInput input;
      input.key = propertyInitialKey(initialInputs.size());
      input.var = nextVar++;
      input.displayName = std::string(kInitialValuePrefix) + site.displayName +
                          " past value " +
                          std::to_string(property.history.size()) + ")";
      BoolExpr* value =
          orExpr(andExpr(propertyStarted, BoolExpr::Var(state.var)),
                 andExpr(notExpr(propertyStarted), BoolExpr::Var(input.var)));
      // In a step that is not enabled the register keeps the value it shows.
      if (heldTicks != nullptr) {
        enable = andExpr(enable, heldTicks);
      }
      state.next = orExpr(andExpr(enable, bit), andExpr(notExpr(enable), value));
      initialInputs.push_back(std::move(input));
      property.history.push_back(std::move(state));
      return value;
    };
    // The detector of a sequence end point runs like a past value: its bits
    // start at zero and neither reset nor disable clears them.
    bool readsEndpoint = false;
    request.endpoint = [&](const std::string& expression,
                           const std::vector<BoolExpr*>& sequenceLeaves,
                           std::string& endpointProblem) -> BoolExpr* {
      CompiledProperty detector;
      try {
        detector = PropertyCompiler(sequenceLeaves, [&nextVar]() {
                     return nextVar++;
                   }).compileCover(parsePropertyTerm(expression));
      } catch (const std::exception& error) {
        detector.unsupportedReason = error.what();
      }
      if (!detector.supported()) {
        endpointProblem = detector.unsupportedReason;
        return nullptr;
      }
      for (const auto& bit : detector.monitor) {
        MonitorState state;
        state.key = propertyStateKey(syntheticStateCount);
        state.var = bit.var;
        state.next = atTick(bit.next, BoolExpr::Var(bit.var));
        state.displayName = "__kepler_property_state_" +
                            std::to_string(syntheticStateCount) + "[0]";
        ++syntheticStateCount;
        property.history.push_back(std::move(state));
      }
      readsEndpoint = true;
      return detector.signal;
    };
    // An end point is kept until the first tick after it (IEEE 1800-2017,
    // Annex F.6.1): a tick in the step where the match ends does not see it.
    request.align = [&](BoolExpr* events, BoolExpr* ticks) -> BoolExpr* {
      if (events == constFalse()) {
        return constFalse();
      }
      MonitorState waiting = newState(
          "__kepler_property_state_" + std::to_string(syntheticStateCount) +
              "[0]",
          nullptr);
      BoolExpr* kept = BoolExpr::Var(waiting.var);
      waiting.next =
          atTick(orExpr(events, andExpr(kept, notExpr(ticks))), kept);
      property.history.push_back(std::move(waiting));
      return andExpr(ticks, kept);
    };
    // A value at the next tick (IEEE 1800-2017, 16.9.4): in a model whose
    // steps are the ticks of the property clock, read one step late, it is
    // the value of the step.
    request.firstStep = [&](std::string& firstProblem) -> BoolExpr* {
      if (resetSteps != 0) {
        firstProblem = "the start state is inside the reset window, where no "
                       "property is checked";
        return nullptr;
      }
      return notExpr(propertyStarted);
    };
    // A statement of an initial procedure runs once, at the start of the
    // run (IEEE 1800-2017, 9.2.1): on the start state, which a reset window
    // begins with. Its property is checked from there on, through the
    // window, where the reset inputs have their active values.
    request.startStep = [&](std::string&) -> BoolExpr* {
      property.fromStart = resetSteps != 0;
      return notExpr(propertyStarted);
    };
    request.future = [&](BoolExpr* bit, BoolExpr* globalTicks, bool endless,
                         std::string& futureProblem) -> BoolExpr* {
      const bool everyStep = globalTicks == constTrue();
      if (!delayedProperty) {
        if (!everyStep && site.kind == PropertyKind::Assume) {
          // The verdict of the assumption comes at the next tick: there has
          // to be one, and the same one for each such assumption.
          if (!endless) {
            futureProblem = "an assumption on a value of the next tick of a "
                            "global clock that may stop";
            return nullptr;
          }
          if (settlingTicks != nullptr && settlingTicks != globalTicks) {
            futureProblem = "an assumption on a value of the next tick of a "
                            "second global clock";
            return nullptr;
          }
        }
        wantsDelay = true;
        heldTicks = globalTicks;
        heldEndless = endless;
        futureProblem = "a value of the next tick of the global clock";
        return nullptr;
      }
      if (heldTicks == nullptr && !everyStep) {
        futureProblem = "a value of the next tick of a global clock that "
                        "does not tick in every step of the model, in a "
                        "property that is read one step late";
        return nullptr;
      }
      property.readsNext = true;
      // The value is the one at the next letter of the trace (IEEE
      // 1800-2017, Annex F.6.3). A register of the property that it reads,
      // as the one of a past value, shows there what it takes at this tick.
      const auto read = bit->getSupportVars();
      std::unordered_map<size_t, BoolExpr*> taken;
      for (const auto& state : property.history) {
        if (read.count(state.var) != 0 && undelayed.count(state.var) == 0) {
          taken.emplace(state.var, state.next);
        }
      }
      if (taken.empty()) {
        return substituteBoolExprVariableExpressions(bit, undelayed,
                                                     undelayMemo);
      }
      for (const size_t var : read) {
        if (const auto now = undelayed.find(var); now != undelayed.end()) {
          taken.emplace(var, now->second);
        }
      }
      std::unordered_map<BoolExpr*, BoolExpr*> memo;
      return substituteBoolExprVariableExpressions(bit, taken, memo);
    };
    request.followsClockLevel = [&](BoolExpr* value) {
      const auto ofModel = modelValueOf.find(value);
      return events.followsClockLevel(ofModel == modelValueOf.end()
                                          ? value
                                          : ofModel->second);
    };
    request.clockIsSignal = [&](size_t clock, BoolExpr* value) {
      if (!model.hasLatches) {
        return false;
      }
      const auto read = value->getSupportVars();
      return std::any_of(
          model.nextStateExprByStateKey.begin(),
          model.nextStateExprByStateKey.end(), [&](const auto& next) {
            const auto var = model.inputVarByKey.find(next.first);
            return var != model.inputVarByKey.end() &&
                   read.count(var->second) != 0 && next.second != nullptr &&
                   next.second->getSupportVars().count(clock) != 0;
          });
    };
    for (const auto& state : sequenceState) {
      request.sequenceVars.insert(state.var);
    }
    const size_t firstInitialInput = initialInputs.size();
    const size_t firstState = syntheticStateCount;
    // Reads the data, and the start of the trace, one step late.
    const auto readLate = [&]() {
      for (size_t bit = 0; bit < site.width; ++bit) {
        request.data[bit] = delay(substitute(modelData[bit]));
      }
      propertyStarted = delay(started);
    };
    if (delayedProperty) {
      readLate();
    }
    TranslatedProperty translated = translator_(request);
    if (wantsDelay && !delayedProperty) {
      property.history.clear();
      initialInputs.resize(firstInitialInput);
      syntheticStateCount = firstState;
      readsEndpoint = false;
      fallingLate = false;
      edgesOfProperty.clear();
      waitsForOther = false;
      delayedValue.clear();
      delayedProperty = true;
      readLate();
      translated = translator_(request);
    }
    if (delayedProperty && translated.clock != nullptr) {
      // The clock as the model has it.
      translated.clock = substituteBoolExprVariableExpressions(
          translated.clock, undelayed, undelayMemo);
    }
    if (translated.severalClocks && !severalClocks && wanted != nullptr) {
      otherClock(translated.unsupportedReason);
      continue;
    }
    if (const auto name = severalClocks
                              ? std::nullopt
                              : latchEnableInput(model, translated.clock)) {
      latchClockInputs.push_back(*name);
      continue;
    }
    std::optional<std::string> clockProblem;
    if (translated.unsupportedReason.empty() && !severalClocks) {
      clockProblem = describeClockProblem(model, translated.clock,
                                          property.falling,
                                          events.followsClockLevel());
      if (clockProblem && wanted != nullptr) {
        otherClock(*clockProblem);
        continue;
      }
    }
    if (property.falling && delayedProperty && heldTicks == nullptr &&
        !clockProblem) {
      unsupported("a property on the falling clock edge in a run where every "
                  "property is read one step late");
      continue;
    }
    if (property.falling && !clockProblem) {
      // A step of the model holds the values the rising clock edge samples.
      // The falling edge of the same clock period samples the registers that
      // the rising edge updates after their update, and everything else as
      // it is in the step: what the model gives a register on the falling
      // edge to read. The property is translated again over those values.
      const auto onFallingEdge = [&] {
        property.history.clear();
        initialInputs.resize(firstInitialInput);
        syntheticStateCount = firstState;
        readsEndpoint = false;
        delayedValue.clear();
        for (size_t bit = 0; bit < site.width; ++bit) {
          request.data[bit] = substitute(substituteBoolExprVariableExpressions(
              modelData[bit], valueAfterRisingEdge, fallingEdgeMemo));
          if (delayedProperty) {
            // The values of the falling edge before: a value of the next
            // tick of a global clock on the falling edge is then the one of
            // this falling edge.
            request.data[bit] = delay(request.data[bit]);
          }
        }
        propertyStarted = delayedProperty ? delay(started) : started;
        translated = translator_(request);
      };
      if (delayedProperty) {
        // The ticks of the global clock, on the values of the falling edge.
        delayedProperty = false;
        heldTicks = nullptr;
        onFallingEdge();
        delayedProperty = true;
      }
      onFallingEdge();
    }
    if (!translated.unsupportedReason.empty()) {
      unsupported(translated.unsupportedReason);
      continue;
    }
    if (clockProblem) {
      unsupported(*clockProblem);
      continue;
    }
    if (site.defines) {
      // The end point of a sequence that a procedure of a checker reads
      // (IEEE 1800-2017, 17.7.3): the frontend left it as a signal without a
      // driver, which is an input of the model. The translator gives its
      // value in a step, the detector of the sequence, and the input is
      // replaced by that value wherever the design and the properties read
      // it: the engines get a definition, not a free input. The registers of
      // the detector run in every step, like those of an assumption. The
      // value is the one of a tick of the clock of the model, so it is
      // defined in the model of one clock, on the edge of that clock.
      const char* mode =
          severalClocks     ? "in a model of several clocks"
          : delayedProperty ? "in a property that is read one step late"
                            : nullptr;
      BoolExpr* signal = modelData.front();
      const SignalKey* input = nullptr;
      if (mode == nullptr && translated.defines != nullptr &&
          signal != nullptr && signal->getOp() == Op::VAR &&
          replacements.count(signal->getId()) == 0) {
        for (const auto& key : model.environmentInputs) {
          const auto var = model.inputVarByKey.find(key);
          if (var != model.inputVarByKey.end() &&
              var->second == signal->getId()) {
            input = &key;
            break;
          }
        }
      }
      if (mode != nullptr || input == nullptr) {
        unsupported(std::string("the end point of a sequence that a "
                                "procedure of a checker reads, ") +
                    (mode != nullptr ? mode
                                     : "on a signal that is not an input of "
                                       "the model"));
        continue;
      }
      // Sequences do not depend on each other in a circle through their end
      // points (16.13.6): neither does a definition read the signal that it
      // defines, nor one that is defined after it.
      std::vector<BoolExpr*> made{translated.defines};
      for (const auto& state : property.history) {
        made.push_back(state.next);
      }
      definitions.insert(definitions.end(), made.begin(), made.end());
      if (std::any_of(definitions.begin(), definitions.end(),
                      [&](BoolExpr* value) {
                        return value->getSupportVars().count(signal->getId()) !=
                               0;
                      })) {
        // LCOV_EXCL_START: only registers of the checker read the signal.
        definitions.resize(definitions.size() - made.size());
        unsupported("the end point of a sequence that a procedure of a "
                    "checker reads, and that depends on itself within one "
                    "step");
        continue;
        // LCOV_EXCL_STOP
      }
      replacements[signal->getId()] = translated.defines;
      substitutionMemo.clear();
      if (const auto name = model.displayNameByKey.find(*input);
          name != model.displayNameByKey.end()) {
        // A defined signal is not a free one.
        const auto free =
            freeSignalOfPort.find(name->second.substr(0, name->second.rfind('[')));
        if (free != freeSignalOfPort.end()) {
          result.freeSignals.erase(
              std::remove(result.freeSignals.begin(), result.freeSignals.end(),
                          free->second),
              result.freeSignals.end());
        }
      }
      property.signal = constFalse();
      property.defines = true;
      property.usable = true;
      prepared.push_back(std::move(property));
      continue;
    }
    property.result.actionWrites = translated.actionWrites;
    property.result.callsNotRun = translated.callsNotRun;

    PropertyTerm term;
    try {
      term = parsePropertyTerm(translated.expression);
    } catch (const std::exception& error) {
      unsupported(error.what());
      continue;
    }
    const auto& leaves = translated.leaves;
    PropertyCompiler compiler(leaves, [&nextVar]() { return nextVar++; });
    const CompiledProperty compiled =
        property.result.kind == PropertyKind::Cover
            ? compiler.compileCover(term)
            : compiler.compileViolation(term);
    if (!compiled.supported()) {
      unsupported(compiled.unsupportedReason);
      continue;
    }
    if (property.fromStart && !compiled.obligations.empty()) {
      // The search of a trace without an end begins after the window.
      unsupported("a statement of an initial procedure with a liveness part, "
                  "in a run with a reset window");
      continue;
    }
    if (property.falling && !compiled.obligations.empty()) {
      // A step of this model is a whole clock period: the falling edge is no
      // step of its own. A liveness part on that edge is checked over the
      // model of several clocks, where the clock is a signal like any other
      // and each of its edges ends a step (Melham, 1990, section 3.1.3;
      // Clarke, Kroening and Yorav, 2003): the property is then read at the
      // steps that end with a falling edge, as it is written, and the search
      // of a trace without an end is the one of any property there. An input
      // keeps its one value of a clock period there: heldInputs.
      if (wanted != nullptr) {
        otherClock("a property with a liveness part on the falling clock edge "
                   "is checked over the model of several clocks",
                   true);
      } else {
        unsupported("a property with a liveness part is not supported on "  // LCOV_EXCL_LINE
                    "the falling clock edge");  // LCOV_EXCL_LINE
      }
      continue;
    }
    if (fallingLate && !compiled.obligations.empty()) {
      // The inputs are not held from one falling edge to the next here.
      unsupported("a property with a liveness part is not supported on the "
                  "falling edge of a design clock when another clock of the "
                  "property is not a clock of the model");
      continue;
    }
    if (diag) {
      fprintf(stderr,
              "FPV diag: property=%s kind=%s leaves=%zu monitor_bits=%zu "
              "expr=%s\n",
              site.displayName.c_str(), propertyKindName(property.result.kind),
              leaves.size(), compiled.monitor.size(),
              translated.expression.c_str());
      fflush(stderr);
    }
    if (holdsInputs) {
      // Sent here from the model of one clock, where an input has one value
      // in a clock period: right for a property on one edge of that clock.
      const bool onFallingEdge =
          !edgesOfProperty.empty() && !edgesOfProperty.begin()->second;
      if (waitsElsewhere() ||
          (property.result.kind != PropertyKind::Assume &&
           (heldInputs.empty() || !clockOfDesign() ||
            !(model.hasStateOfBothPhases() ||
              (onFallingEdge && !compiled.obligations.empty()))))) {
        needsFreeInputs();
        unsupported("a property that reads inputs that may change in any step");
        continue;
      }
    }
    if (delayedProperty && heldTicks != nullptr && heldTicks != constTrue() &&
        !compiled.obligations.empty() &&
        (!heldEndless || property.result.kind == PropertyKind::Assume)) {
      unsupported(property.result.kind == PropertyKind::Assume
                      ? "a liveness assumption on a value of the next tick of a "
                        "global clock that does not tick in every step of the "
                        "model"
                      : "a property with a liveness part that reads a value of "
                        "the next tick of a global clock that may stop");
      continue;
    }
    // A liveness assumption in the forms `s_eventually b` and
    // `a |-> s_eventually b` goes into the tableau of the liveness check as
    // it is. One in another form is read in one property with each liveness
    // claim: joinClaim below.
    if (property.result.kind == PropertyKind::Assume &&
        !compiled.obligations.empty() &&
        (!compiled.monitor.empty() || readsEndpoint ||
         std::any_of(compiled.obligations.begin(), compiled.obligations.end(),
                     [](const PropertyObligation& obligation) {
                       return obligation.stay != nullptr;
                     }))) {
      if (readsEndpoint) {
        unsupported("a liveness assumption that reads the end point of a "
                    "sequence is not supported");
        continue;
      }
      property.joined = true;
      property.term = term;
      property.leaves = leaves;
      property.disable = translated.disable;
    }
    // A property makes no claim during the reset window or while disabled,
    // and drops its pending attempts then.
    BoolExpr* const window = property.fromStart ? constFalse() : inReset;
    BoolExpr* propertyInReset = window;
    if (delayedProperty) {
      // Before its first step the property has no earlier step to read.
      MonitorState live = newState("__kepler_property_state_" +
                                       std::to_string(syntheticStateCount) +
                                       "[0]",
                                   constTrue());
      live.next = atTick(constTrue(), BoolExpr::Var(live.var));
      propertyInReset =
          orExpr(notExpr(BoolExpr::Var(live.var)), delay(window));
      property.history.push_back(std::move(live));
      property.delayed = true;
      property.held = heldTicks != nullptr && heldTicks != constTrue();
    }
    property.inReset = propertyInReset;
    BoolExpr* const checked =
        andExpr(notExpr(propertyInReset), notExpr(translated.disable));
    BoolExpr* active = checked;
    if (property.held) {
      // A verdict comes at a tick of the global clock only.
      active = andExpr(active, heldTicks);
      if (property.result.kind == PropertyKind::Assume) {
        settlingTicks = heldTicks;
      }
    }
    BoolExpr* enabled = active;
    // Of an assumption kept for the one-property reading, what a step shows
    // is used as of any assumption. When only a trace without an end shows
    // its violations, nothing of this compilation is used.
    const bool monitored = !property.joined || compiled.choices.empty();
    property.signal =
        monitored ? BoolExpr::simplify(andExpr(compiled.signal, active))
                  : constFalse();
    if (property.result.kind != PropertyKind::Assume &&
        translated.disable != constFalse()) {
      property.enabled = BoolExpr::simplify(enabled);
    }
    for (const auto& obligation : compiled.obligations) {
      if (property.joined) {
        break;
      }
      BoolExpr* trigger = BoolExpr::simplify(andExpr(obligation.trigger, active));
      BoolExpr* target = nullptr;
      BoolExpr* stay = obligation.stay;
      if (property.held) {
        // The letters of the trace are the ticks of the global clock (IEEE
        // 1800-2017, Annex F.3.1): what is owed is met at one of them, and
        // what must stay is read at each of them. As that clock never stops
        // (Zhang, Mallet, Zhang and Liu, 2024, definition 2.1), an infinite
        // trace of the model has infinitely many.
        target = andExpr(heldTicks, orExpr(obligation.target, notExpr(checked)));
        if (stay != nullptr) {
          stay = orExpr(stay, notExpr(heldTicks));
        }
      } else {
        target = orExpr(obligation.target, notExpr(active));
      }
      target = BoolExpr::simplify(target);
      // Never started, or met at once: nothing to check.
      if (trigger != constFalse() && target != constTrue()) {
        property.obligations.push_back({trigger, target, stay});
      }
    }
    const auto gated = [&](const std::vector<PropertyMonitorBit>& bits,
                           std::vector<MonitorState>& states) {
      for (const auto& bit : bits) {
        MonitorState state;
        state.key = propertyStateKey(syntheticStateCount);
        state.var = bit.var;
        state.next = BoolExpr::simplify(
            property.held ? orExpr(andExpr(active, bit.next),
                                   andExpr(notExpr(heldTicks),
                                           BoolExpr::Var(bit.var)))
                          : andExpr(active, bit.next));
        state.displayName = "__kepler_property_state_" +
                            std::to_string(syntheticStateCount) + "[0]";
        ++syntheticStateCount;
        states.push_back(std::move(state));
      }
    };
    if (monitored) {
      gated(compiled.monitor, property.monitor);
    }
    // What makes an attempt more than vacuous (IEEE 1800, 16.14.8), as a
    // detector of its own: for an implication, a match of its left side. The
    // vacuity check asks whether it is ever reached.
    if (property.result.kind == PropertyKind::Assert) {
      bool leftSideOnly = false;
      const CompiledProperty matched =
          compiler.compileNotVacuous(term, leftSideOnly);
      if (matched.supported()) {
        property.trigger = BoolExpr::simplify(andExpr(matched.signal, active));
        gated(matched.monitor, property.triggerMonitor);
        property.vacuity =
            translated.immediate
                ? "the assertion is never reached"
                : leftSideOnly
                      ? "the left side of the implication never matches"
                      : "no attempt meets the conditions inside the "
                        "property (left sides of implications, `if` "
                        "conditions)";
      }
    }
    // What the monitor leaves free in every step is an input of the model.
    for (const size_t var : compiled.choices) {
      if (property.joined) {
        break;
      }
      InitialInput input;
      input.key = propertyInitialKey(initialInputs.size());
      input.var = var;
      input.displayName = "__kepler_property_choice_" +
                          std::to_string(initialInputs.size()) + "[0]";
      input.hidden = true;
      initialInputs.push_back(std::move(input));
    }
    property.usable = true;
    prepared.push_back(std::move(property));
  }
  if (!latchClockInputs.empty()) {
    clockInputs.insert(clockInputs.end(), latchClockInputs.begin(),
                       latchClockInputs.end());
    return check(maxK, severalClocks, only, wanted, everyProperty,
                 std::move(clockInputs), delayEvery, freeInputs);
  }
  if (holdsInputs) {
    bool answers = false;
    for (size_t i = 0; i < sites.size(); ++i) {
      answers = answers || ((*only)[i] && !(*freeInputs)[i] &&
                            sites[i].kind != PropertyKind::Assume);
    }
    // Two clocks that only properties read are no clock of the design.
    if (!answers || assumesElsewhere ||
        std::any_of(moreClockInputs.begin(), moreClockInputs.end(),
                    [&](const auto& name) {
                      return name != moreClockInputs.front();
                    })) {
      freeInputs->assign(sites.size(), true);
      return result;
    }
  }
  if (!moreClockInputs.empty()) {
    clockInputs.insert(clockInputs.end(), moreClockInputs.begin(),
                       moreClockInputs.end());
    return check(maxK, true, only, wanted, everyProperty,
                 std::move(clockInputs), delayEvery, freeInputs);
  }
  for (size_t i = 0; wantsEvery && i < sites.size(); ++i) {
    if (!(*wanted)[i]) {
      (*wanted)[i] = true;
      (*freeInputs)[i] = !model.hasStateOfBothPhases();
    }
  }
  // An assumption read one step late rules out a trace one step late: every
  // property is then read one step late, so that no check ends a step early.
  // So is a liveness claim that is read in one property with an assumption.
  // An assumption read at the ticks of a slower global clock is not: see
  // settled below.
  const bool anyJoined =
      std::any_of(prepared.begin(), prepared.end(),
                  [](const PreparedProperty& property) {
                    return property.usable && property.joined;
                  });
  if (!delayEvery &&
      std::any_of(prepared.begin(), prepared.end(),
                  [&](const PreparedProperty& property) {
                    return property.usable && property.delayed &&
                           !property.held &&
                           (property.result.kind == PropertyKind::Assume ||
                            (anyJoined && !property.obligations.empty()));
                  })) {
    return check(maxK, severalClocks, only, wanted, everyProperty,
                 std::move(clockInputs), true, freeInputs);
  }

  // Shared part of every check: the design with its reset sequence, without
  // its own outputs, plus the monitors of the assumptions.
  std::vector<std::string> clockNames;
  for (const auto& clock : modelClocks) {
    clockNames.push_back(clock.name);
  }
  SequentialDesignModel base;
  base.syntheticVarFloor = model.syntheticVarFloor;
  std::vector<std::string> hiddenInputNames;
  std::vector<std::string> heldInputNames;
  // Name of an input bit "port[bit]" in a trace: a free signal goes by its path.
  const auto inputName = [&](const std::string& name) {
    const size_t bit = name.rfind('[');
    const auto free = freeSignalOfPort.find(name.substr(0, bit));
    return free == freeSignalOfPort.end() ? name
                                          : free->second + name.substr(bit);
  };
  for (const auto& key : model.environmentInputs) {
    const auto var = model.inputVarByKey.find(key);
    if (var == model.inputVarByKey.end() ||
        resetPortKeys.find(key) != resetPortKeys.end() ||
        modelClockByLevel.count(var->second) != 0) {
      continue;
    }
    base.environmentInputs.push_back(key);
    base.inputVarByKey.emplace(key, var->second);
    if (const auto name = model.displayNameByKey.find(key);
        name != model.displayNameByKey.end()) {
      base.displayNameByKey.emplace(key, inputName(name->second));
      if (runsLikeTheClock(var->second)) {
        hiddenInputNames.push_back(inputName(name->second));
      }
      if (!heldInputs.empty()) {
        heldInputNames.push_back(inputName(name->second));
      }
    }
  }
  for (const auto& input : initialInputs) {
    base.environmentInputs.push_back(input.key);
    base.inputVarByKey.emplace(input.key, input.var);
    base.displayNameByKey.emplace(input.key, input.displayName);
    if (input.hidden) {
      hiddenInputNames.push_back(input.displayName);
    }
  }
  base.topInputKeys = base.environmentInputs;
  const auto nextValues = events.nextValues(started);
  for (const auto& key : model.stateBits) {
    const auto var = model.inputVarByKey.find(key);
    const auto next = model.nextStateExprByStateKey.find(key);
    if (var == model.inputVarByKey.end() ||
        next == model.nextStateExprByStateKey.end() || next->second == nullptr) {
      continue;  // LCOV_EXCL_LINE
    }
    MonitorState state;
    state.key = key;
    state.var = var->second;
    const auto value = nextValues.find(var->second);
    state.next =
        substitute(value == nextValues.end() ? next->second : value->second);
    if (const auto name = model.displayNameByKey.find(key);
        name != model.displayNameByKey.end()) {
      state.displayName = name->second;
    }
    const auto initial = initialValues.find(key);
    addState(base, state, initial != initialValues.end() && initial->second);
  }
  for (const auto& state : sequenceState) {
    addState(base, state, false);
  }
  for (MonitorState& state : eventState) {
    state.next = substitute(events.keptValues().at(state.var));
    addState(base, state, false);
  }
  for (const auto& clock : modelClocks) {
    MonitorState level;
    level.key = clock.key;
    level.var = clock.level;
    level.next = clock.next;
    level.displayName = clock.name;
    addState(base, level, false);
  }

  // Design part of a waveform: the clock, the inputs, the reset ports as the
  // reset sequence drives them, and the registers.
  std::vector<WaveformSignal> designSignals;
  if (waveforms_) {
    const auto shown = [&](size_t var) {
      const auto replaced = replacements.find(var);
      return replaced != replacements.end() ? replaced->second
                                            : BoolExpr::Var(var);
    };
    for (const auto& key : model.environmentInputs) {
      const auto var = model.inputVarByKey.find(key);
      const auto name = model.displayNameByKey.find(key);
      if (var == model.inputVarByKey.end() ||
          name == model.displayNameByKey.end()) {
        continue;  // LCOV_EXCL_LINE
      }
      WaveformSignal signal =
          portSignal(top_, name->second, shown(var->second));
      const std::string port = name->second.substr(0, name->second.rfind('['));
      signal.role = WaveformSignal::Role::Input;
      if (const auto free = freeSignalOfPort.find(port);
          free != freeSignalOfPort.end()) {
        signal.role = WaveformSignal::Role::Free;
        signal.name.replace(0, port.size(), free->second);
      }
      signal.clock = std::find(hiddenInputNames.begin(), hiddenInputNames.end(),
                               inputName(name->second)) !=
                     hiddenInputNames.end();
      signal.clockLevel = modelClockByLevel.count(var->second) != 0;
      designSignals.push_back(std::move(signal));
    }
    for (const auto& key : model.stateBits) {
      const auto var = base.inputVarByKey.find(key);
      if (var == base.inputVarByKey.end()) {
        continue;  // LCOV_EXCL_LINE
      }
      designSignals.push_back(
          registerSignal(model, key, shown(var->second)));
    }
  }

  BoolExpr* assumptionViolated = constFalse();
  // By the assumptions of initial procedures in a run with a reset window.
  BoolExpr* startAssumptionViolated = constFalse();
  size_t unsupportedAssumptions = 0;
  // Liveness assumptions restrict the infinite traces, so they bear on the
  // liveness part of an assertion only.
  std::vector<PropertyObligation> assumedObligations;
  // Those in another form: read in one property with each liveness claim.
  std::vector<const PreparedProperty*> joinedAssumptions;
  size_t livenessAssumptions = 0;
  for (auto& property : prepared) {
    if (property.result.kind != PropertyKind::Assume) {
      continue;
    }
    if (!property.usable) {
      ++unsupportedAssumptions;
      continue;
    }
    property.result.status = PropertyStatus::Assumed;
    if (property.joined) {
      ++livenessAssumptions;
      joinedAssumptions.push_back(&property);
    }
    if (!property.obligations.empty()) {
      ++livenessAssumptions;
      assumedObligations.insert(assumedObligations.end(),
                                property.obligations.begin(),
                                property.obligations.end());
    }
    assumptionViolated = orExpr(assumptionViolated, property.signal);
    if (property.fromStart) {
      startAssumptionViolated =
          orExpr(startAssumptionViolated, property.signal);
    }
    for (const auto& state : property.monitor) {
      addState(base, state, false);
    }
    for (const auto& state : property.history) {
      addState(base, state, false);
    }
  }
  for (const auto& state : heldInputs) {
    addState(base, state, &state == &heldInputs.front());
  }
  // An assumption broken in an earlier step rules the trace out for good.
  BoolExpr* constraintBroken = assumptionViolated;
  // Broken before the step: what a property read one step late, whose
  // verdict in a step is the one of the step before, is checked against.
  BoolExpr* brokenBefore = constFalse();
  if (assumptionViolated != constFalse()) {
    MonitorState sticky = newState("__kepler_assumption_broken[0]", nullptr);
    brokenBefore = BoolExpr::Var(sticky.var);
    constraintBroken = orExpr(BoolExpr::Var(sticky.var), assumptionViolated);
    sticky.next = andExpr(notExpr(inReset), constraintBroken);
    if (startAssumptionViolated != constFalse()) {
      // An assumption of an initial procedure is also checked in the reset
      // window: a trace that breaks it there stays ruled out.
      sticky.next = orExpr(
          sticky.next,
          andExpr(inReset, orExpr(BoolExpr::Var(sticky.var),
                                  startAssumptionViolated)));
    }
    sticky.next = BoolExpr::simplify(sticky.next);
    addState(base, sticky, false);
  }
  // With an assumption on the next tick of a slower global clock, whether a
  // trace keeps the assumptions up to a step is known at the first tick after
  // it (IEEE 1800-2017, 16.9.4 and Annex F.6.3), and an assumed property is a
  // hypothesis for the others (16.14.2). What a property shows is then taken
  // up at that tick: an event of one clock that another one takes at its next
  // tick (Clarke, Kroening and Yorav, 2003, section 2.2). That clock never
  // stops, so no event is lost.
  std::unordered_map<BoolExpr*, BoolExpr*> settledSignals;
  const auto settled = [&](BoolExpr* signal) {
    if (settlingTicks == nullptr || signal == nullptr ||
        signal == constFalse()) {
      return signal;
    }
    const auto [found, added] = settledSignals.emplace(signal, nullptr);
    if (added) {
      MonitorState waiting =
          newState("__kepler_settling_" +
                       std::to_string(settledSignals.size() - 1) + "[0]",
                   nullptr);
      BoolExpr* kept = BoolExpr::Var(waiting.var);
      waiting.next = BoolExpr::simplify(
          orExpr(signal, andExpr(kept, notExpr(settlingTicks))));
      addState(base, waiting, false);
      found->second = andExpr(settlingTicks, kept);
    }
    return found->second;
  };
  // The monitors of all the checks: each check gets those that it reads.
  for (auto& property : prepared) {
    if (!property.usable || property.result.kind == PropertyKind::Assume) {
      continue;
    }
    property.signal = settled(property.signal);
    property.trigger = settled(property.trigger);
    property.enabled = settled(property.enabled);
    for (const auto* states :
         {&property.monitor, &property.history, &property.triggerMonitor}) {
      for (const auto& state : *states) {
        addState(base, state, false);
      }
    }
  }
  const ConeFinder cones(base);

  const std::string unsupportedAssumptionNote =
      unsupportedAssumptions == 0
          ? std::string()
          : "\nNote: " + std::to_string(unsupportedAssumptions) +
                " unsupported assumption(s) were not applied, so this trace "
                "may break them.";
  const auto engineReasons = [](const SequentialEquivalenceResult& sec) {
    std::vector<std::string> reasons = sec.skippedObservedOutputs;
    if (reasons.empty()) {
      reasons.push_back(sec.reason);
    }
    return joinReasons(reasons);
  };

  // Proves with the selected engine, after induction when asked for PDR,
  // that `bad` is 0 in every step of the model of `cones`. Returns the reason when the
  // engine gives up. With `pdrQueries`, a PDR search ends inconclusive after
  // that many solver queries. The search ends at step `last`.
  const auto proveNever = [&](const ConeFinder& cones,
                              BoolExpr* bad, size_t index,
                              SequentialEquivalenceResult& sec, size_t last,
                              size_t pdrQueries = 0)
      -> std::optional<std::string> {
    SequentialDesignModel candidate = cones.reduce(bad);
    const SignalKey outputKey = propertyOutputKey(index);
    const std::string outputName = prepared[index].result.name + "[0]";
    candidate.observedOutputs.push_back(outputKey);
    candidate.allObservedOutputs.push_back(outputKey);
    candidate.topOutputKeys.push_back(outputKey);
    candidate.displayNameByKey[outputKey] = outputName;
    candidate.observedOutputExprByKey[outputKey] =
        BoolExpr::simplify(notExpr(bad));

    // The reference side holds the checked signal at constant 1 over the same
    // inputs, so the equivalence engines prove "always 1" for the candidate.
    SequentialDesignModel reference;
    reference.environmentInputs = candidate.environmentInputs;
    reference.topInputKeys = candidate.topInputKeys;
    reference.syntheticVarFloor = candidate.syntheticVarFloor;
    for (const auto& key : candidate.environmentInputs) {
      reference.inputVarByKey.emplace(key, candidate.inputVarByKey.at(key));
      if (const auto name = candidate.displayNameByKey.find(key);
          name != candidate.displayNameByKey.end()) {
        reference.displayNameByKey.emplace(key, name->second);
      }
    }
    reference.observedOutputs.push_back(outputKey);
    reference.allObservedOutputs.push_back(outputKey);
    reference.topOutputKeys.push_back(outputKey);
    reference.displayNameByKey[outputKey] = outputName;
    reference.observedOutputExprByKey[outputKey] = constTrue();

    try {
      // No reset specification here: the reset sequence is already in the
      // model, and every state bit has an initial value.
      const auto prove = [&](SecEngine engine, size_t steps) {
        SequentialEquivalenceStrategy strategy(
            nullptr, nullptr, solverType_, engine, SecEncoding::Binary,
            SecResetSpec{});
        InternalRelationOptions relationOptions;
        relationOptions.learnInternalRelations = false;
        relationOptions.binaryRelationRound = false;
        strategy.setInternalRelationOptions(relationOptions);
        strategy.setPdrQueryLimit(pdrQueries);
        sec = strategy.compareFromInitialStates(candidate, reference, steps);
        return sec.status != SequentialEquivalenceStatus::Inconclusive;
      };
      // Induction over a few steps decides some checks that PDR does not
      // finish: Sheeran, Singh and Stalmarck, "Checking Safety Properties
      // Using Induction and a SAT-Solver" (2000). PDR takes the others.
      if (engine_ != SecEngine::Pdr || inductionSteps_ == 0 ||
          !prove(SecEngine::KInduction, std::min(last, inductionSteps_))) {
        prove(engine_, last);
      }
    } catch (const std::exception& error) {
      return std::string(error.what());
    }
    return std::nullopt;
  };

  // Liveness part of an assertion. The claim "every obligation is met, on
  // every trace that meets the assumed obligations" is false exactly when the
  // model has an infinite trace of the negated claim. Such a trace is made a
  // reachable bad step, so the engine can prove that there is none:
  //
  // 1. Tableau of the negated claim, after Clarke, Grumberg and Hamaguchi,
  //    "Another Look at LTL Model Checking" (1994). The one temporal operator
  //    needed is F h = true U h. Each subformula F h gets the variable of its
  //    elementary formula X F h, free in every step, and holds where
  //    sat(F h) = sat(h) | variable. The transition relation makes the
  //    variable of a step equal sat(F h) of the next step, and the fairness
  //    constraint of F h is !sat(F h) | sat(h). "h from some step on for
  //    good" is F G h, with G h = !F !h.
  // 2. A fair infinite trace is a loop, found as in Biere, Artho and Schuppan,
  //    "Liveness Checking as Safety Checking" (2002): a free `save` input
  //    records the state once, one bit per fairness constraint remembers that
  //    it held since then, and the step is bad when the state equals the
  //    record and every bit is set. The state is every variable, inputs
  //    included, that the check depends on: the cone of influence reduction
  //    for loop detection of Schuppan, "Liveness Checking as Safety Checking
  //    to Find Shortest Counterexamples to Linear Time Properties" (2005),
  //    section 6.4. The other variables follow from any of their values, so
  //    the trace goes on forever whatever they are.
  struct LivenessCheck {
    BoolExpr* bad = nullptr;
    // Input that marks the first cycle of the loop in a trace.
    std::string loopStartName;
    // 1 from the first cycle of the loop on.
    BoolExpr* inLoop = nullptr;
    std::vector<std::string> hiddenNames;
  };
  // What a claim becomes when it is read in one property with the liveness
  // assumptions that the tableau does not take.
  struct JoinedClaim {
    std::vector<PropertyObligation> obligations;
    std::vector<MonitorState> states;
    // Variables that are free in every step.
    std::vector<size_t> choices;
    // Non-empty when the assumptions could not be read with the claim.
    std::string problem;
  };
  const auto addLivenessCheck =
      [&](SequentialDesignModel& candidate,
          const std::vector<PropertyObligation>& claimed,
          const JoinedClaim* joined = nullptr) {
        LivenessCheck check;
        size_t inputCount = initialInputs.size();
        if (joined != nullptr) {
          for (const auto& state : joined->states) {
            addState(candidate, state, false);
          }
          for (const size_t var : joined->choices) {
            const SignalKey key = propertyInitialKey(inputCount);
            const std::string displayName =
                "__kepler_property_choice_" + std::to_string(inputCount++) +
                "[0]";
            candidate.environmentInputs.push_back(key);
            candidate.topInputKeys.push_back(key);
            candidate.inputVarByKey.emplace(key, var);
            candidate.displayNameByKey.emplace(key, displayName);
            check.hiddenNames.push_back(displayName);
          }
        }
        const auto newInput = [&](const std::string& displayName) {
          const SignalKey key = propertyInitialKey(inputCount++);
          const size_t var = nextVar++;
          candidate.environmentInputs.push_back(key);
          candidate.topInputKeys.push_back(key);
          candidate.inputVarByKey.emplace(key, var);
          candidate.displayNameByKey.emplace(key, displayName);
          check.hiddenNames.push_back(displayName);
          return BoolExpr::Var(var);
        };

        struct Eventuality {
          BoolExpr* operand = nullptr;   // sat(h)
          BoolExpr* variable = nullptr;  // variable of X F h
          BoolExpr* holds = nullptr;     // sat(F h)
        };
        std::vector<Eventuality> eventualities;
        std::unordered_map<BoolExpr*, BoolExpr*> holdsByOperand;
        // sat(F operand); one variable per distinct subformula.
        const auto eventually = [&](BoolExpr* operand) {
          if (const auto found = holdsByOperand.find(operand);
              found != holdsByOperand.end()) {
            return found->second;
          }
          Eventuality eventuality;
          eventuality.operand = operand;
          eventuality.variable = newInput(
              "__kepler_tableau_" + std::to_string(eventualities.size()) + "[0]");
          eventuality.holds = orExpr(operand, eventuality.variable);
          eventualities.push_back(eventuality);
          holdsByOperand.emplace(operand, eventuality.holds);
          return eventuality.holds;
        };
        // sat(F (trigger & !F target)): the obligation is left unmet. With a
        // part that may stay instead, what is awaited is target | G stay.
        const auto unmet = [&](const PropertyObligation& obligation) {
          BoolExpr* awaited = obligation.target;
          if (obligation.stay != nullptr) {
            awaited = orExpr(
                awaited, notExpr(eventually(notExpr(obligation.stay))));
          }
          BoolExpr* targetLater = eventually(awaited);
          return eventually(andExpr(obligation.trigger, notExpr(targetLater)));
        };
        BoolExpr* negatedClaim = constFalse();
        for (const auto& obligation : claimed) {
          negatedClaim = orExpr(negatedClaim, unmet(obligation));
        }
        for (const auto& obligation : assumedObligations) {
          negatedClaim = andExpr(negatedClaim, notExpr(unmet(obligation)));
        }

        // The tableau starts in sat(negated claim) at the first checked step
        // and follows its transition relation afterwards.
        MonitorState running =
            newState("__kepler_tableau_running[0]", notExpr(inReset));
        BoolExpr* isRunning = BoolExpr::Var(running.var);
        BoolExpr* mismatch = constFalse();
        for (size_t i = 0; i < eventualities.size(); ++i) {
          const MonitorState previous =
              newState("__kepler_tableau_previous_" + std::to_string(i) + "[0]",
                       eventualities[i].variable);
          mismatch = orExpr(mismatch, xorExpr(BoolExpr::Var(previous.var),
                                              eventualities[i].holds));
          addState(candidate, previous, false);
        }
        BoolExpr* tableauViolated =
            orExpr(andExpr(isRunning, mismatch),
                   andExpr(andExpr(notExpr(inReset), notExpr(isRunning)),
                           notExpr(negatedClaim)));
        MonitorState tableauBroken =
            newState("__kepler_tableau_broken[0]", nullptr);
        BoolExpr* tableauBrokenNow =
            orExpr(BoolExpr::Var(tableauBroken.var), tableauViolated);
        tableauBroken.next = tableauBrokenNow;
        addState(candidate, running, false);
        addState(candidate, tableauBroken, false);

        // Loop check over the variables that the check depends on.
        std::vector<const BoolExpr*> read{tableauBrokenNow, constraintBroken};
        for (const auto& eventuality : eventualities) {
          read.push_back(eventuality.holds);
          read.push_back(eventuality.operand);
        }
        for (const auto& clock : modelClocks) {
          read.push_back(BoolExpr::Var(clock.level));
        }
        const auto cone = ConeFinder(candidate).find(std::move(read));
        std::vector<BoolExpr*> recorded;
        for (const size_t state : cone.states) {
          recorded.push_back(BoolExpr::Var(
              candidate.inputVarByKey.at(candidate.stateBits[state])));
        }
        for (const size_t input : cone.inputs) {
          recorded.push_back(BoolExpr::Var(
              candidate.inputVarByKey.at(candidate.environmentInputs[input])));
        }
        check.loopStartName = "__kepler_loop_start[0]";
        BoolExpr* save = newInput(check.loopStartName);
        MonitorState saved = newState("__kepler_loop_saved[0]", nullptr);
        BoolExpr* isSaved = BoolExpr::Var(saved.var);
        saved.next = orExpr(isSaved, save);
        check.inLoop = saved.next;
        BoolExpr* record = andExpr(save, notExpr(isSaved));
        BoolExpr* looped = isSaved;
        for (size_t i = 0; i < recorded.size(); ++i) {
          MonitorState copy = newState(
              "__kepler_loop_copy_" + std::to_string(i) + "[0]", nullptr);
          BoolExpr* held = BoolExpr::Var(copy.var);
          copy.next = orExpr(andExpr(record, recorded[i]),
                             andExpr(notExpr(record), held));
          looped = andExpr(looped, notExpr(xorExpr(recorded[i], held)));
          addState(candidate, copy, false);
        }
        check.bad = andExpr(
            looped, notExpr(orExpr(constraintBroken, tableauBrokenNow)));
        for (size_t i = 0; i < eventualities.size(); ++i) {
          MonitorState seen = newState(
              "__kepler_loop_fair_" + std::to_string(i) + "[0]", nullptr);
          BoolExpr* isSeen = BoolExpr::Var(seen.var);
          BoolExpr* fair = orExpr(notExpr(eventualities[i].holds),
                                  eventualities[i].operand);
          seen.next = orExpr(isSeen, andExpr(fair, orExpr(save, isSaved)));
          check.bad = andExpr(check.bad, isSeen);
          addState(candidate, seen, false);
        }
        // Every clock of the design keeps running, as a clock of a system
        // that runs without end ticks without end (Zhang, Mallet, Zhang and
        // Liu, "Specification and Verification of Multi-Clock Systems Using
        // a Temporal Logic with Clock Constraints", Formal Aspects of
        // Computing, 2024, definition 2.1): on the loop each one is 1 in
        // some step and 0 in some step, two fairness conditions of the same
        // loop check (Biere, Artho and Schuppan, 2002). A clock that only
        // properties read may stop.
        for (size_t i = 0; i < modelClocks.size(); ++i) {
          if (modelClocks[i].free) {
            continue;
          }
          for (const bool level : {true, false}) {
            MonitorState seen = newState("__kepler_loop_clock_" +
                                             std::to_string(i) +
                                             (level ? "_high" : "_low") + "[0]",
                                         nullptr);
            BoolExpr* isSeen = BoolExpr::Var(seen.var);
            BoolExpr* now = level ? modelClocks[i].now
                                  : notExpr(modelClocks[i].now);
            seen.next = orExpr(isSeen, andExpr(now, orExpr(save, isSaved)));
            check.bad = andExpr(check.bad, isSeen);
            addState(candidate, seen, false);
          }
        }
        addState(candidate, saved, false);
        return check;
      };

  // A liveness assumption in a form that the tableau does not take is read
  // in one property with the claim: "the assumptions imply the claim", begun
  // once, in the first checked step. A trace violates that property when the
  // automaton of its negation accepts it (Vardi, "An Automata-Theoretic
  // Approach to Linear Temporal Logic", 1996, section 4.2): one automaton of
  // the assumptions and the negated claim together, with one set of parts
  // that must be left again and again (Miyano and Hayashi, "Alternating
  // Finite Automata on omega-Words", 1984, theorem 5.1). It is the automaton
  // that PropertyCompiler follows for any property that an attempt can
  // violate by waiting for ever. Each claim gets its own: no automaton of an
  // assumption alone is added to the design, and no assumption becomes a
  // fairness condition of its own.
  const auto joinClaim = [&](const PreparedProperty& property) {
    JoinedClaim joined;
    std::vector<BoolExpr*> leaves;
    const auto read = [&](BoolExpr* value) {
      leaves.push_back(value);
      return leafTerm(leaves.size() - 1);
    };
    // The first checked step.
    MonitorState begun = newState("__kepler_joined_begun[0]", nullptr);
    BoolExpr* checked = notExpr(delayEvery ? property.inReset : inReset);
    begun.next = orExpr(BoolExpr::Var(begun.var), checked);
    BoolExpr* first = andExpr(checked, notExpr(BoolExpr::Var(begun.var)));
    joined.states.push_back(begun);
    // Every attempt of every assumption holds. An attempt that the disable
    // condition ends is disabled, neither held nor violated (IEEE 1800-2017,
    // 16.12 and Annex F): it rules no trace out, as `accept_on` of the
    // condition says.
    // An assumption on a clock begins an attempt at each tick of that
    // clock: `always` under the clock, which counts its ticks (IEEE
    // 1800-2017, Annex F.5.1, rewrite rules for clocks, and F.5.3.1).
    std::optional<PropertyTerm> assumed;
    for (const auto* assumption : joinedAssumptions) {
      PropertyTerm term = assumption->term;
      shiftLeaves(term, leaves.size());
      leaves.insert(leaves.end(), assumption->leaves.begin(),
                    assumption->leaves.end());
      // The clock written in front, and of two clocks in a row the second.
      std::optional<PropertyTerm> ticks;
      std::string clock;
      while (term.items.size() == 3 &&
             (ticks ? term.op() == "clock" || term.op() == "clock_gated"
                    : term.op() == "clock_edge" || term.op() == "clock_iff")) {
        clock = term.op() == "clock_edge" || term.op() == "clock"
                    ? "clock"
                    : "clock_gated";
        ticks = std::move(term.items[1]);
        PropertyTerm body = std::move(term.items[2]);
        term = std::move(body);
      }
      if (assumption->disable != constFalse()) {
        term =
            listTerm("accept_on", {read(assumption->disable), std::move(term)});
      }
      term = listTerm("always", {std::move(term)});
      if (ticks) {
        term = listTerm(clock, {std::move(*ticks), std::move(term)});
      }
      assumed = assumed ? listTerm("and", {std::move(*assumed), std::move(term)})
                        : std::move(term);
    }
    // The claim: every obligation is met.
    std::optional<PropertyTerm> claim;
    for (const auto& obligation : property.obligations) {
      PropertyTerm met = read(obligation.target);
      if (obligation.stay != nullptr) {
        met = listTerm(
            "or", {std::move(met), listTerm("always", {read(obligation.stay)})});
      }
      PropertyTerm term = listTerm(
          "always",
          {listTerm("implies", {read(obligation.trigger),
                                listTerm("s_eventually", {std::move(met)})})});
      claim = claim ? listTerm("and", {std::move(*claim), std::move(term)})
                    : std::move(term);
    }
    PropertyTerm whole = listTerm(
        "implies",
        {read(first), listTerm("property_implies",
                               {std::move(*assumed), std::move(*claim)})});
    const CompiledProperty compiled =
        PropertyCompiler(leaves, [&nextVar]() { return nextVar++; })
            .compileViolation(whole, true);
    if (!compiled.supported()) {
      joined.problem = compiled.unsupportedReason;
      return joined;
    }
    for (const auto& bit : compiled.monitor) {
      MonitorState state;
      state.key = propertyStateKey(syntheticStateCount);
      state.var = bit.var;
      state.next = bit.next;
      state.displayName = "__kepler_property_state_" +
                          std::to_string(syntheticStateCount) + "[0]";
      ++syntheticStateCount;
      joined.states.push_back(std::move(state));
    }
    joined.obligations = compiled.obligations;
    joined.choices = compiled.choices;
    return joined;
  };

  const bool anyFalling =
      std::any_of(prepared.begin(), prepared.end(),
                  [](const PreparedProperty& property) {
                    return property.usable && property.falling;
                  });
  // Adds the trace of a failed check, or of a covered cover, as a waveform:
  // the design signals, the nets the property reads, and a marker of the
  // last step.
  const auto addWaveform = [&](const SequentialDesignModel& checked,
                               const SequentialEquivalenceResult& found,
                               PropertyResult& failed,
                               const std::vector<WaveformSignal>& read,
                               BoolExpr* bad, BoolExpr* loop, bool falling) {
    const std::string outcome =
        failed.status == PropertyStatus::Covered ? "covered" : "failed";
    WaveformRequest request;
    request.top = top_->getName().getString();
    request.signals = designSignals;
    request.signals.insert(request.signals.end(), read.begin(), read.end());
    std::string scope = failed.name;
    std::replace(scope.begin(), scope.end(), '/', '.');
    request.signals.push_back({scope + "." + outcome, bad, false});
    request.bad = bad;
    request.comment.push_back(
        "Property " + failed.name + " [" + propertyKindName(failed.kind) + "]" +
        (failed.source.empty() ? "" : " " + failed.source) +
        ": " + outcome +
        (found.bound < resetSteps ? " at reset cycle " : " at cycle ") +
        std::to_string(failed.bound) + ".");
    if (resetSteps != 0) {
      request.comment.push_back(
          "The first " + std::to_string(resetSteps) +
          (severalClocks ? " step(s) are the reset window, in which every "
                           "clock rises once in two steps; cycle 0 follows "
                           "them."
                         : " clock period(s) are the reset cycles; cycle 0 "
                           "follows them."));
    }
    if (falling) {
      request.comment.push_back(
          "The property is sampled on the falling clock edge that ends a clock "
          "period: a register that the rising edge updates is read with its "
          "value of the next period.");
    }
    request.fallingEdge = anyFalling;
    if (loop != nullptr) {
      request.signals.push_back({scope + ".loop", loop, false});
      request.comment.push_back(
          "The steps where `loop` is 1 go on forever: in the signals that the "
          "property depends on, the last step repeats the first of them.");
    }
    if (found.witness.has_value()) {
      failed.waveform =
          buildVcd(checked, *found.witness, request, &failed.testbench);
    }
    if (failed.waveform.empty()) {
      // LCOV_EXCL_START
      failed.detail += "\nNote: no waveform, the trace could not be replayed "
                       "on the model.";
      // LCOV_EXCL_STOP
    }
  };

  // Disable conditions that a legal trace leaves: asked once for all the
  // assertions that share one.
  std::unordered_set<BoolExpr*> enabledOnce;
  // Steps between the one where a check of the property ends and the cycle
  // that is reported for it.
  const auto stepsLate = [&](const PreparedProperty& property) -> size_t {
    return property.delayed && !property.held && settlingTicks == nullptr ? 1
                                                                          : 0;
  };
  // Reason of an inconclusive verdict: how far the search went, in cycles
  // after the reset, when the engine tells.
  const auto searchedDetail = [&](const SequentialEquivalenceResult& sec,
                                  bool isCover, size_t late = 0) {
    if (!sec.searchedSteps.has_value()) {
      return sec.reason;
    }
    std::string detail =
        *sec.searchedSteps < resetSteps + late
            ? "No cycle after the reset was checked."
            : (isCover ? "Not covered" : "No failure found") +
                  std::string(" up to cycle ") +
                  std::to_string(*sec.searchedSteps - resetSteps - late) + ".";
    const std::string limit = maxCycles_ != 0 ? "max_cycles" : "max_k";
    if (!sec.reachedMaxK) {
      detail += " The search stopped at its work limit, before " + limit + ".";
    } else if (engine_ != SecEngine::Bmc) {
      detail += " Raise " + limit + " to finish the " +
                std::string(isCover ? "search." : "proof.");
    }
    return detail;
  };
  for (size_t index = 0; index < prepared.size(); ++index) {
    auto& property = prepared[index];
    if (!property.usable || property.result.kind == PropertyKind::Assume) {
      continue;
    }
    // The checked signal is 1 in a legal step: no violation (or no cover hit)
    // on a trace that kept every assumption so far.
    // A value of the next tick of the global clock is a value of the step
    // itself: the assumptions hold in that step too, as an assumed property
    // is a hypothesis for the asserted ones (IEEE 1800-2017, 16.14.2).
    BoolExpr* broken =
        property.delayed && !delayEvery && !property.readsNext &&
                settlingTicks == nullptr
            ? brokenBefore
            : constraintBroken;
    BoolExpr* bad = andExpr(property.signal, notExpr(broken));
    SequentialEquivalenceResult sec;
    if (bad == constFalse() && !property.obligations.empty()) {
      // Liveness only: no step can violate the property.
      sec.status = SequentialEquivalenceStatus::Equivalent;
    } else if (const auto error = proveNever(
                   cones, bad, index, sec,
                   maxCycles_ != 0 ? lastStep + stepsLate(property)
                                   : lastStep)) {
      property.result.status = PropertyStatus::Inconclusive;
      property.result.detail = *error;
      continue;
    }

    const bool isCover = property.result.kind == PropertyKind::Cover;
    property.result.bound = sec.bound;
    switch (sec.status) {
      case SequentialEquivalenceStatus::Equivalent:
        property.result.status =
            isCover ? PropertyStatus::Unreachable : PropertyStatus::Proved;
        break;
      case SequentialEquivalenceStatus::Different:
        property.result.status =
            isCover ? PropertyStatus::Covered : PropertyStatus::Failed;
        // Steps are counted from the first cycle after the reset window. A
        // statement of an initial procedure can fail inside the window: its
        // cycle is then a reset cycle, counted from the start state.
        property.result.bound =
            sec.bound >= resetSteps ? sec.bound - resetSteps
                                    : (property.fromStart ? sec.bound : 0);
        property.result.detail =
            formatInputTrace(sec.reason, resetSteps, hiddenInputNames,
                             clockNames,
                             heldInputs.empty() ? nullptr : &heldInputNames) +
            unsupportedAssumptionNote;
        if (property.fromStart && sec.bound < resetSteps) {
          property.result.detail +=
              "\nNote: the cycle reported is a reset cycle: a statement of an "
              "initial procedure is checked from the start state on.";
        }
        if (settlingTicks != nullptr) {
          property.result.detail +=
              "\nNote: an assumption reads a value of the next tick of the "
              "global clock: the cycle reported is the one of the next tick, "
              "where it is known that the assumption holds.";
        } else if (property.held) {
          // IEEE 1800-2017, 16.9.4: a message may give the time step where
          // the outcome is known.
          property.result.detail +=
              "\nNote: the property reads a value of the next tick of the "
              "global clock: the cycle reported is the one of that tick, "
              "where the value is known.";
        } else if (property.delayed && property.result.bound != 0) {
          --property.result.bound;
          property.result.detail +=
              "\nNote: the property reads every value one step late, to see "
              "the edges of its clock: the trace goes one cycle past the "
              "cycle reported, to show the edge that ends it.";
        }
        if (livenessAssumptions != 0) {
          property.result.detail +=
              "\nNote: " + std::to_string(livenessAssumptions) +
              " liveness assumption(s) apply to liveness assertions only, so "
              "this trace may break them.";
        }
        if (waveforms_) {
          addWaveform(base, sec, property.result, property.signals, bad,
                      nullptr, property.falling);
        }
        break;
      case SequentialEquivalenceStatus::Unsupported:
        property.result.status = PropertyStatus::Unsupported;
        property.result.detail = engineReasons(sec);
        break;
      default:
        property.result.status = PropertyStatus::Inconclusive;
        property.result.detail =
            searchedDetail(sec, isCover, stepsLate(property));
        break;
    }
    // Vacuity of a proved implication: the vacuous pass of Beer, Ben-David,
    // Eisner and Rodeh, "Efficient Detection of Vacuity in ACTL Formulas"
    // (CAV 1997), and for a sequence on the left the antecedent failure of
    // Ben-David, Fisman and Ruah, "Temporal Antecedent Failure: Refining
    // Vacuity" (CONCUR 2007). The property holds for the one reason that no
    // legal trace ever matches its left side. That is one more check of the
    // same kind: the match is never reached. An assertion that is disabled in
    // every step of every legal trace holds for no better reason, so the same
    // is asked of the steps where it is enabled. A cover that is never reached
    // may be disabled in every step too.
    const auto checkVacuity = [&]() {
      const bool unreachable =
          property.result.status == PropertyStatus::Unreachable;
      if (property.result.status != PropertyStatus::Proved && !unreachable) {
        return;
      }
      // Whether a legal trace has a step where `signal` is 1.
      const auto isReached = [&](BoolExpr* signal) -> std::optional<bool> {
        BoolExpr* legal =
            BoolExpr::simplify(andExpr(signal, notExpr(broken)));
        if (legal == constFalse()) {
          return false;
        }
        SequentialEquivalenceResult never;
        const auto open =
            proveNever(cones, legal, index, never, lastStep, vacuityQueryLimit_);
        if (!open && never.status == SequentialEquivalenceStatus::Equivalent) {
          return false;
        }
        if (!open && never.status == SequentialEquivalenceStatus::Different) {
          return true;
        }
        property.result.detail =
            "vacuity not decided: " + (open ? *open : engineReasons(never));
        return std::nullopt;
      };
      if (property.trigger != nullptr && !unreachable) {
        const auto matched = isReached(property.trigger);
        if (matched.has_value()) {
          property.result.vacuous = !*matched;
        }
        if (matched.value_or(true)) {
          return;
        }
      }
      if (property.enabled != nullptr &&
          enabledOnce.find(property.enabled) == enabledOnce.end()) {
        const auto enabled = isReached(property.enabled);
        if (enabled == std::optional<bool>(false)) {
          if (unreachable) {
            property.result.detail =
                "the cover is always disabled, so nothing was searched";
            return;
          }
          property.result.vacuous = true;
          property.result.detail =
              "the property is always disabled, so nothing was checked";
          return;
        }
        if (enabled.has_value()) {
          enabledOnce.insert(property.enabled);
        }
      }
      if (property.trigger != nullptr && !unreachable) {
        property.result.detail = property.vacuity;
      }
    };
    // A cover that no step reaches may still be reached by a trace without
    // an end: the same check, on what the negation of the property owes. A
    // bounded search proves no part of a property, so it looks at both.
    const bool searching = engine_ == SecEngine::Bmc &&
                           property.result.status == PropertyStatus::Inconclusive;
    if (property.obligations.empty() ||
        (!searching &&
         property.result.status !=
             (isCover ? PropertyStatus::Unreachable : PropertyStatus::Proved))) {
      checkVacuity();
      continue;
    }

    SequentialDesignModel candidate = base;
    JoinedClaim joined;
    if (!joinedAssumptions.empty()) {
      joined = joinClaim(property);
    }
    const bool together = !joinedAssumptions.empty() && joined.problem.empty();
    const LivenessCheck check =
        together ? addLivenessCheck(candidate, joined.obligations, &joined)
                 : addLivenessCheck(candidate, property.obligations);
    SequentialEquivalenceResult live;
    if (const auto error =
            proveNever(ConeFinder(candidate), check.bad, index, live, lastStep)) {
      property.result.status = PropertyStatus::Inconclusive;
      property.result.detail = *error;
      continue;
    }
    switch (live.status) {
      case SequentialEquivalenceStatus::Equivalent:
        if (!searching) {
          property.result.bound = live.bound;
        }
        break;
      case SequentialEquivalenceStatus::Different: {
        property.result.status =
            isCover ? PropertyStatus::Covered : PropertyStatus::Failed;
        // The trace ends in the step that repeats the first step of its loop.
        const size_t last =
            live.bound >= resetSteps ? live.bound - resetSteps : 0;
        property.result.bound = last;
        std::vector<std::string> hidden = hiddenInputNames;
        hidden.insert(hidden.end(), check.hiddenNames.begin(),
                      check.hiddenNames.end());
        property.result.detail =
            formatInputTrace(live.reason, resetSteps, hidden, clockNames,
                             heldInputs.empty() ? nullptr : &heldInputNames);
        if (const auto start = firstCycleWith(live.reason, check.loopStartName);
            start && *start >= resetSteps && *start - resetSteps < last) {
          const size_t first = *start - resetSteps;
          property.result.detail +=
              "\nLoop: cycle " + std::to_string(last) + " repeats cycle " +
              std::to_string(first) + ", so cycles " + std::to_string(first) +
              " to " + std::to_string(last - 1) + " go on forever.";
        }
        property.result.detail += unsupportedAssumptionNote;
        if (!joinedAssumptions.empty() && !together) {
          property.result.detail +=
              "\nNote: " + std::to_string(joinedAssumptions.size()) +
              " liveness assumption(s) could not be read together with this "
              "property (" + joined.problem + "), so this trace may break them.";
        }
        if (waveforms_) {
          addWaveform(candidate, live, property.result, property.signals,
                      check.bad, check.inLoop, property.falling);
        }
        break;
      }
      case SequentialEquivalenceStatus::Unsupported:
        property.result.status = PropertyStatus::Unsupported;
        property.result.detail = engineReasons(live);
        break;
      default:
        property.result.status = PropertyStatus::Inconclusive;
        property.result.detail = searchedDetail(live, isCover);
        break;
    }
    checkVacuity();
  }

  for (auto& property : prepared) {
    if (!property.defines) {
      result.properties.push_back(std::move(property.result));
    }
  }
  return result;
}

}  // namespace KEPLER_FORMAL::SEC
