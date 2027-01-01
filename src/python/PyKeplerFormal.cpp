// Copyright 2024-2026 keplertech.io
// SPDX-License-Identifier: Apache-2.0

#define PY_SSIZE_T_CLEAN
#include <Python.h>

#include <cstring>
#include <exception>
#include <memory>
#include <string>
#include <string_view>
#include <unordered_set>
#include <utility>
#include <vector>

#include "KeplerBorrowedDesigns.h"
#include "KeplerNajaRuntime.h"
#include "SNLDesign.h"

#ifndef KEPLER_FORMAL_VERSION
#define KEPLER_FORMAL_VERSION "0+unknown"
#endif

#ifndef KEPLER_FORMAL_GIT_HASH
#define KEPLER_FORMAL_GIT_HASH "unknown"
#endif

namespace {

struct PyObjectDeleter {
  void operator()(PyObject *object) const { Py_XDECREF(object); }
};

using OwnedPyObject = std::unique_ptr<PyObject, PyObjectDeleter>;

typedef struct {
  PyObject_HEAD
  PyObject *designOwner;
  PyObject *sourceOwner;
  void *design;
} PyNativeDesign;

PyTypeObject *nativeDesignType = nullptr;

bool ensureGilEnabled() {
#ifdef Py_GIL_DISABLED
  // Importing this GIL-requiring module normally enables the GIL, but an
  // explicit PYTHON_GIL=0 / -X gil=0 overrides that protection.
  OwnedPyObject sys(PyImport_ImportModule("sys"));
  if (sys == nullptr) {
    return false;
  }
  OwnedPyObject isGilEnabled(PyObject_GetAttrString(sys.get(), "_is_gil_enabled"));
  if (isGilEnabled == nullptr) {
    return false;
  }
  OwnedPyObject gilEnabled(PyObject_CallNoArgs(isGilEnabled.get()));
  if (gilEnabled == nullptr) {
    return false;
  }
  const int hasGil = PyObject_IsTrue(gilEnabled.get());
  if (hasGil < 0) {
    return false;
  }
  if (!hasGil) {
    PyErr_SetString(PyExc_RuntimeError,
                    "Kepler Formal requires Python's GIL; use PYTHON_GIL=1 "
                    "or -X gil=1 for verification");
    return false;
  }
#endif
  return true;
}

void nativeDesignDealloc(PyNativeDesign *self) {
  PyObject_GC_UnTrack(self);
  Py_CLEAR(self->designOwner);
  Py_CLEAR(self->sourceOwner);
  PyTypeObject *type = Py_TYPE(self);
  type->tp_free(reinterpret_cast<PyObject *>(self));
  Py_DECREF(type);
}

int nativeDesignTraverse(PyNativeDesign *self, visitproc visit, void *arg) {
  Py_VISIT(self->designOwner);
  Py_VISIT(self->sourceOwner);
  return 0;
}

int nativeDesignClear(PyNativeDesign *self) {
  Py_CLEAR(self->designOwner);
  Py_CLEAR(self->sourceOwner);
  self->design = nullptr;
  return 0;
}

PyObject *nativeDesignNew(PyTypeObject *, PyObject *, PyObject *) {
  PyErr_SetString(PyExc_TypeError,
                  "NativeDesign objects are created by from_najaeda()");
  return nullptr;
}

PyObject *nativeDesignRepr(PyNativeDesign *) {
  return PyUnicode_FromString("<kepler_formal.NativeDesign: borrowed NajaEDA design>");
}

PyObject *nativeDesignSource(PyNativeDesign *self, void *) {
  if (self->sourceOwner == nullptr) {
    PyErr_SetString(PyExc_ReferenceError, "NativeDesign is no longer valid");
    return nullptr;
  }
  return Py_NewRef(self->sourceOwner);
}

PyObject *nativeDesignNajaedaDesign(PyNativeDesign *self, void *) {
  if (self->designOwner == nullptr) {
    PyErr_SetString(PyExc_ReferenceError, "NativeDesign is no longer valid");
    return nullptr;
  }
  return Py_NewRef(self->designOwner);
}

PyGetSetDef nativeDesignGetSet[] = {
    {const_cast<char *>("source"),
     reinterpret_cast<getter>(nativeDesignSource), nullptr,
     const_cast<char *>("Original object captured by from_najaeda()."), nullptr},
    {const_cast<char *>("najaeda_design"),
     reinterpret_cast<getter>(nativeDesignNajaedaDesign), nullptr,
     const_cast<char *>("Resolved raw najaeda.naja.SNLDesign."), nullptr},
    {nullptr, nullptr, nullptr, nullptr, nullptr},
};

PyType_Slot nativeDesignSlots[] = {
    {Py_tp_dealloc, reinterpret_cast<void *>(nativeDesignDealloc)},
    {Py_tp_traverse, reinterpret_cast<void *>(nativeDesignTraverse)},
    {Py_tp_clear, reinterpret_cast<void *>(nativeDesignClear)},
    {Py_tp_new, reinterpret_cast<void *>(nativeDesignNew)},
    {Py_tp_repr, reinterpret_cast<void *>(nativeDesignRepr)},
    {Py_tp_getset, reinterpret_cast<void *>(nativeDesignGetSet)},
    {Py_tp_doc,
     const_cast<char *>(
         "Stable borrowed-design handle retaining its NajaEDA Python wrappers.")},
    {0, nullptr},
};

PyType_Spec nativeDesignSpec = {
    "kepler_formal.NativeDesign",
    sizeof(PyNativeDesign),
    0,
    Py_TPFLAGS_DEFAULT | Py_TPFLAGS_HAVE_GC,
    nativeDesignSlots,
};

int setDictItem(PyObject *dictionary, const char *key, PyObject *value) {
  if (value == nullptr) {
    return -1;
  }
  const int status = PyDict_SetItemString(dictionary, key, value);
  Py_DECREF(value);
  return status;
}

PyObject *optionalString(const std::string &value) {
  if (value.empty()) {
    Py_RETURN_NONE;
  }
  return PyUnicode_DecodeUTF8(value.data(), value.size(), "surrogateescape");
}

PyObject *stringList(const std::vector<std::string> &values) {
  PyObject *list = PyList_New(static_cast<Py_ssize_t>(values.size()));
  if (list == nullptr) {
    return nullptr;
  }
  for (size_t i = 0; i < values.size(); ++i) {
    PyObject *value = PyUnicode_DecodeUTF8(values[i].data(), values[i].size(),
                                           "surrogateescape");
    if (value == nullptr) {
      Py_DECREF(list);
      return nullptr;
    }
    PyList_SET_ITEM(list, static_cast<Py_ssize_t>(i), value);
  }
  return list;
}

PyObject *resultToDictionary(const KEPLER_FORMAL::RunResult &result) {
  PyObject *dictionary = PyDict_New();
  if (dictionary == nullptr) {
    return nullptr;
  }

  const auto set = [&](const char *key, PyObject *value) {
    if (setDictItem(dictionary, key, value) < 0) {
      Py_DECREF(dictionary);
      return false;
    }
    return true;
  };

  if (!set("status",
           PyUnicode_FromString(KEPLER_FORMAL::runStatusName(result.status))) ||
      !set("exit_code", PyLong_FromLong(result.exitCode)) ||
      !set("input_format", optionalString(result.inputFormat)) ||
      !set("verification", optionalString(result.verification)) ||
      !set("log_file", optionalString(result.logFile)) ||
      !set("bound", PyLong_FromSize_t(result.bound)) ||
      !set("reason", optionalString(result.reason)) ||
      !set("covered_outputs", PyLong_FromSize_t(result.coveredOutputs)) ||
      !set("total_outputs", PyLong_FromSize_t(result.totalOutputs)) ||
      !set("proven_outputs", PyLong_FromSize_t(result.provenOutputs)) ||
      !set("unproven_outputs", stringList(result.unprovenOutputs)) ||
      !set("skipped_observed_outputs",
           stringList(result.skippedObservedOutputs))) {
    return nullptr;
  }
  return dictionary;
}


bool dictionaryString(PyObject *dictionary, const char *key,
                      std::string &value, bool allowNone = false) {
  PyObject *item = PyDict_GetItemString(dictionary, key);
  if (item == nullptr || (allowNone && item == Py_None)) {
    return true;
  }
  if (!PyUnicode_Check(item)) {
    PyErr_Format(PyExc_TypeError, "%s must be a string%s", key,
                 allowNone ? " or None" : "");
    return false;
  }
  Py_ssize_t size = 0;
  const char *data = PyUnicode_AsUTF8AndSize(item, &size);
  if (data == nullptr) {
    return false;
  }
  value.assign(data, static_cast<size_t>(size));
  if (value.find('\0') != std::string::npos) {
    PyErr_Format(PyExc_ValueError, "%s cannot contain NUL bytes", key);
    return false;
  }
  return true;
}

bool dictionaryBoolean(PyObject *dictionary, const char *key, bool &value) {
  PyObject *item = PyDict_GetItemString(dictionary, key);
  if (item == nullptr) {
    return true;
  }
  if (!PyBool_Check(item)) {
    PyErr_Format(PyExc_TypeError, "%s must be a bool", key);
    return false;
  }
  value = item == Py_True;
  return true;
}

bool dictionarySize(PyObject *dictionary, const char *key, size_t &value) {
  PyObject *item = PyDict_GetItemString(dictionary, key);
  if (item == nullptr || item == Py_None) {
    return true;
  }
  if (!PyLong_Check(item) || PyBool_Check(item)) {
    PyErr_Format(PyExc_TypeError, "%s must be a non-negative integer", key);
    return false;
  }
  const size_t parsed = PyLong_AsSize_t(item);
  if (parsed == static_cast<size_t>(-1) && PyErr_Occurred()) {
    return false;
  }
  value = parsed;
  return true;
}

bool dictionaryBoundaryPairs(PyObject *dictionary, const char *key,
                             KEPLER_FORMAL::BoundaryPairs &value) {
  PyObject *item = PyDict_GetItemString(dictionary, key);
  if (item == nullptr) {
    return true;
  }
  if (!PyList_Check(item) && !PyTuple_Check(item)) {
    PyErr_Format(PyExc_TypeError,
                 "%s must be a list or tuple of path pairs", key);
    return false;
  }
  OwnedPyObject pairs(
      PySequence_Fast(item, "set_as_boundary must be a list or tuple"));
  if (pairs == nullptr) {
    return false;
  }
  KEPLER_FORMAL::BoundaryPairs parsed;
  const Py_ssize_t pairCount = PySequence_Fast_GET_SIZE(pairs.get());
  parsed.reserve(static_cast<size_t>(pairCount));
  for (Py_ssize_t index = 0; index < pairCount; ++index) {
    PyObject *pair = PySequence_Fast_GET_ITEM(pairs.get(), index);
    if (!PyList_Check(pair) && !PyTuple_Check(pair)) {
      PyErr_Format(PyExc_TypeError,
                   "%s[%zd] must be a list or tuple of two paths", key,
                   index);
      return false;
    }
    OwnedPyObject pathPair(
        PySequence_Fast(pair, "boundary path pair must be a list or tuple"));
    if (pathPair == nullptr) {
      return false;
    }
    if (PySequence_Fast_GET_SIZE(pathPair.get()) != 2) {
      PyErr_Format(PyExc_ValueError,
                   "%s[%zd] must contain exactly two paths", key, index);
      return false;
    }
    std::string paths[2];
    for (Py_ssize_t side = 0; side < 2; ++side) {
      PyObject *path = PySequence_Fast_GET_ITEM(pathPair.get(), side);
      if (!PyUnicode_Check(path)) {
        PyErr_Format(PyExc_TypeError, "%s[%zd][%zd] must be a string", key,
                     index, side);
        return false;
      }
      Py_ssize_t size = 0;
      const char *data = PyUnicode_AsUTF8AndSize(path, &size);
      if (data == nullptr) {
        return false;
      }
      paths[side].assign(data, static_cast<size_t>(size));
      if (paths[side].empty()) {
        PyErr_Format(PyExc_ValueError, "%s[%zd][%zd] must not be empty", key,
                     index, side);
        return false;
      }
      if (paths[side].find('\0') != std::string::npos) {
        PyErr_Format(PyExc_ValueError,
                     "%s[%zd][%zd] cannot contain NUL bytes", key, index,
                     side);
        return false;
      }
    }
    parsed.emplace_back(std::move(paths[0]), std::move(paths[1]));
  }
  value = std::move(parsed);
  return true;
}

bool dictionaryResetPorts(PyObject *dictionary, const char *key,
                          KEPLER_FORMAL::SEC::SecResetSpec &value) {
  PyObject *item = PyDict_GetItemString(dictionary, key);
  if (item == nullptr) {
    return true;
  }
  if (!PyList_Check(item) && !PyTuple_Check(item)) {
    PyErr_Format(PyExc_TypeError,
                 "%s must be a list or tuple of (name, active_value) pairs",
                 key);
    return false;
  }
  OwnedPyObject ports(
      PySequence_Fast(item, "sec_reset_ports must be a list or tuple"));
  if (ports == nullptr) {
    return false;
  }
  std::vector<KEPLER_FORMAL::SEC::SecResetPortSpec> parsed;
  const Py_ssize_t portCount = PySequence_Fast_GET_SIZE(ports.get());
  parsed.reserve(static_cast<size_t>(portCount));
  for (Py_ssize_t index = 0; index < portCount; ++index) {
    PyObject *port = PySequence_Fast_GET_ITEM(ports.get(), index);
    if (!PyList_Check(port) && !PyTuple_Check(port)) {
      PyErr_Format(PyExc_TypeError,
                   "%s[%zd] must be a (name, active_value) pair", key, index);
      return false;
    }
    OwnedPyObject pair(
        PySequence_Fast(port, "reset port must be a list or tuple"));
    if (pair == nullptr) {
      return false;
    }
    if (PySequence_Fast_GET_SIZE(pair.get()) != 2) {
      PyErr_Format(PyExc_ValueError,
                   "%s[%zd] must contain exactly a name and an active value",
                   key, index);
      return false;
    }
    PyObject *name = PySequence_Fast_GET_ITEM(pair.get(), 0);
    PyObject *active = PySequence_Fast_GET_ITEM(pair.get(), 1);
    if (!PyUnicode_Check(name)) {
      PyErr_Format(PyExc_TypeError, "%s[%zd][0] must be a string", key, index);
      return false;
    }
    if (!PyBool_Check(active)) {
      PyErr_Format(PyExc_TypeError, "%s[%zd][1] must be a bool", key, index);
      return false;
    }
    Py_ssize_t size = 0;
    const char *data = PyUnicode_AsUTF8AndSize(name, &size);
    if (data == nullptr) {
      return false;
    }
    KEPLER_FORMAL::SEC::SecResetPortSpec spec;
    spec.name.assign(data, static_cast<size_t>(size));
    spec.activeValue = active == Py_True;
    if (spec.name.empty()) {
      PyErr_Format(PyExc_ValueError, "%s[%zd][0] must not be empty", key,
                   index);
      return false;
    }
    if (spec.name.find('\0') != std::string::npos) {
      PyErr_Format(PyExc_ValueError, "%s[%zd][0] cannot contain NUL bytes",
                   key, index);
      return false;
    }
    for (const auto &previous : parsed) {
      if (previous.name == spec.name) {
        PyErr_Format(PyExc_ValueError, "duplicate reset port `%s`",
                     spec.name.c_str());
        return false;
      }
    }
    parsed.push_back(std::move(spec));
  }
  value.ports = std::move(parsed);
  return true;
}

bool dictionaryStrings(PyObject *dictionary, const char *key,
                       std::vector<std::string> &value) {
  PyObject *item = PyDict_GetItemString(dictionary, key);
  if (item == nullptr) {
    return true;
  }
  if (!PyList_Check(item) && !PyTuple_Check(item)) {
    PyErr_Format(PyExc_TypeError, "%s must be a list or tuple of strings",
                 key);
    return false;
  }
  OwnedPyObject items(PySequence_Fast(item, "expected a list or tuple"));
  if (items == nullptr) {
    return false;
  }
  std::vector<std::string> parsed;
  const Py_ssize_t count = PySequence_Fast_GET_SIZE(items.get());
  parsed.reserve(static_cast<size_t>(count));
  for (Py_ssize_t index = 0; index < count; ++index) {
    PyObject *text = PySequence_Fast_GET_ITEM(items.get(), index);
    Py_ssize_t size = 0;
    const char *data =
        PyUnicode_Check(text) ? PyUnicode_AsUTF8AndSize(text, &size) : nullptr;
    if (data == nullptr) {
      if (!PyErr_Occurred()) {
        PyErr_Format(PyExc_TypeError, "%s[%zd] must be a string", key, index);
      }
      return false;
    }
    parsed.emplace_back(data, static_cast<size_t>(size));
    if (parsed.back().empty() ||
        parsed.back().find('\0') != std::string::npos) {
      PyErr_Format(PyExc_ValueError,
                   "%s[%zd] must not be empty or contain NUL bytes", key,
                   index);
      return false;
    }
  }
  value = std::move(parsed);
  return true;
}

bool optionNamesAllowed(PyObject *object, const char *function,
                        const std::unordered_set<std::string_view> &allowed) {
  if (!PyDict_Check(object)) {
    PyErr_Format(PyExc_TypeError, "%s() native options must be a dict",
                 function);
    return false;
  }
  Py_ssize_t position = 0;
  PyObject *key = nullptr;
  PyObject *value = nullptr;
  while (PyDict_Next(object, &position, &key, &value)) {
    if (!PyUnicode_Check(key)) {
      PyErr_Format(PyExc_TypeError, "%s() option names must be strings",
                   function);
      return false;
    }
    const char *name = PyUnicode_AsUTF8(key);
    if (name == nullptr) {
      return false;
    }
    if (!allowed.contains(name)) {
      PyErr_Format(PyExc_TypeError, "unknown %s() native option: %s", function,
                   name);
      return false;
    }
  }
  return true;
}

bool parseSolver(const std::string &solver,
                 KEPLER_FORMAL::Config::SolverType &value) {
  if (solver == "kissat") {
    value = KEPLER_FORMAL::Config::SolverType::KISSAT;
  } else if (solver == "cadical") {
    value = KEPLER_FORMAL::Config::SolverType::CADICAL;
  } else if (solver == "glucose") {
    value = KEPLER_FORMAL::Config::SolverType::GLUCOSE;
  } else {
    PyErr_SetString(PyExc_ValueError,
                    "solver must be 'kissat', 'cadical', or 'glucose'");
    return false;
  }
  return true;
}

bool parseSecEngine(const std::string &engine,
                    KEPLER_FORMAL::SEC::SecEngine &value,
                    bool ofProperties = false) {
  if (engine == "pdr") {
    value = KEPLER_FORMAL::SEC::SecEngine::Pdr;
  } else if (engine == "k_induction") {
    value = KEPLER_FORMAL::SEC::SecEngine::KInduction;
  } else if (engine == "imc") {
    value = KEPLER_FORMAL::SEC::SecEngine::Imc;
  } else if (engine == "bmc" && ofProperties) {
    value = KEPLER_FORMAL::SEC::SecEngine::Bmc;
  } else {
    PyErr_SetString(
        PyExc_ValueError,
        ofProperties
            ? "sec_engine must be 'pdr', 'k_induction', 'imc', or 'bmc'"
            : "sec_engine must be 'pdr', 'k_induction', or 'imc'");
    return false;
  }
  return true;
}

bool logLevelAllowed(const std::string &logLevel) {
  if (!logLevel.empty() && logLevel != "debug" && logLevel != "info") {
    PyErr_SetString(PyExc_ValueError,
                    "log_level must be 'debug', 'info', or None");
    return false;
  }
  return true;
}

bool parseBorrowedOptions(PyObject *object,
                          KEPLER_FORMAL::BorrowedDesignOptions &options) {
  static const std::unordered_set<std::string_view> allowedKeys = {
      "mode",          "solver",          "max_k",
      "sec_engine",    "sec_encoding",    "allow_boundary_mismatch",
      "set_as_boundary", "report_skipped_outputs", "log_file", "log_level",
      "learn_internal_relations", "allow_x_equality_in_internal_relations",
      "binary_relation_round", "signal_correspondence", "latch_abstraction",
      "data_latch_model", "sec_memory_bit_limit", "sec_compare_at_rising_edge",
      "sec_reset_cycles", "sec_reset_ports", "sec_reset_clocks",
      "sec_reset_search_query_limit", "btor2_export_path",
      "btor2_dump_only", "signal_correspondence_step",
      "ignore_unconnected_ports", "cnf_export_path", "po_cnf_export_path",
      "cex_report", "export_schematic_trace", "output_dir",
      "design1_sources", "design2_sources"};
  if (!optionNamesAllowed(object, "verify_designs", allowedKeys)) {
    return false;
  }

  std::string mode = "lec";
  std::string solver = "kissat";
  std::string secEngine = "pdr";
  std::string secEncoding = "dual_rail_steady";
  if (!dictionaryString(object, "mode", mode) ||
      !dictionaryString(object, "solver", solver) ||
      !dictionaryString(object, "sec_engine", secEngine) ||
      !dictionaryString(object, "sec_encoding", secEncoding) ||
      !dictionaryString(object, "log_file", options.logFile, true) ||
      !dictionaryString(object, "log_level", options.logLevel, true) ||
      !dictionarySize(object, "max_k", options.maxK) ||
      !dictionaryBoundaryPairs(object, "set_as_boundary",
                               options.setAsBoundary) ||
      !dictionaryBoolean(object, "allow_boundary_mismatch",
                         options.allowBoundaryMismatch) ||
      !dictionaryBoolean(object, "learn_internal_relations",
                         options.internalRelationOptions.learnInternalRelations) ||
      !dictionaryBoolean(object, "allow_x_equality_in_internal_relations",
                         options.internalRelationOptions.allowXEqualityInInternalRelations) ||
      !dictionaryBoolean(object, "binary_relation_round",
                         options.internalRelationOptions.binaryRelationRound) ||
      !dictionaryBoolean(object, "signal_correspondence",
                         options.internalRelationOptions.signalCorrespondence) ||
      !dictionaryBoolean(object, "latch_abstraction", options.latchAbstraction) ||
      !dictionaryBoolean(object, "data_latch_model", options.dataLatchModel) ||
      !dictionarySize(object, "sec_memory_bit_limit", options.memoryBitLimit) ||
      !dictionaryString(object, "sec_compare_at_rising_edge", options.comparedClock,
                        true) ||
      !dictionarySize(object, "sec_reset_cycles", options.secReset.cycles) ||
      !dictionaryResetPorts(object, "sec_reset_ports", options.secReset) ||
      !dictionaryStrings(object, "sec_reset_clocks", options.secReset.clocks) ||
      !dictionarySize(object, "sec_reset_search_query_limit",
                      options.secReset.searchQueryLimit) ||
      !dictionaryString(object, "btor2_export_path", options.btor2Export.path,
                        true) ||
      !dictionaryBoolean(object, "btor2_dump_only",
                         options.btor2Export.dumpOnly) ||
      !dictionaryBoolean(object, "report_skipped_outputs",
                         options.reportSkippedOutputs) ||
      !dictionarySize(object, "signal_correspondence_step",
                      options.internalRelationOptions.signalCorrespondenceStep) ||
      !dictionaryBoolean(object, "ignore_unconnected_ports",
                         options.ignoreUnconnectedPorts) ||
      !dictionaryString(object, "cnf_export_path", options.cnfExportPath,
                        true) ||
      !dictionaryString(object, "po_cnf_export_path", options.poCnfExportPath,
                        true) ||
      !dictionaryString(object, "cex_report", options.cexReportPath, true) ||
      !dictionaryBoolean(object, "export_schematic_trace",
                         options.exportSchematicTrace) ||
      !dictionaryString(object, "output_dir", options.outputDirectory, true) ||
      !dictionaryStrings(object, "design1_sources", options.sources[0]) ||
      !dictionaryStrings(object, "design2_sources", options.sources[1])) {
    return false;
  }

  const bool resetRequested =
      options.secReset.cycles != 0 || !options.secReset.ports.empty() ||
      !options.secReset.clocks.empty();
  const bool exportRequested =
      options.btor2Export.enabled() || options.btor2Export.dumpOnly;
  if (mode == "lec") {
    options.mode = KEPLER_FORMAL::BorrowedVerificationMode::LEC;
    if (!options.internalRelationOptions.learnInternalRelations ||
        !options.internalRelationOptions.allowXEqualityInInternalRelations ||
        !options.internalRelationOptions.binaryRelationRound ||
        !options.internalRelationOptions.signalCorrespondence ||
        options.internalRelationOptions.signalCorrespondenceStep != 1) {
      PyErr_SetString(PyExc_ValueError,
                      "Internal relation options are only supported for SEC");
      return false;
    }
    if (!options.latchAbstraction || !options.dataLatchModel) {
      PyErr_SetString(PyExc_ValueError,
                      "Latch model options are only supported for SEC");
      return false;
    }
    if (options.memoryBitLimit != KEPLER_FORMAL::Config::kDefaultSecMemoryBitLimit) {
      PyErr_SetString(PyExc_ValueError,
                      "sec_memory_bit_limit is only supported for SEC");
      return false;
    }
    if (!options.comparedClock.empty()) {
      PyErr_SetString(PyExc_ValueError,
                      "sec_compare_at_rising_edge is only supported for SEC");
      return false;
    }
    if (resetRequested) {
      PyErr_SetString(PyExc_ValueError,
                      "SEC reset bootstrap is only supported for SEC");
      return false;
    }
    if (exportRequested) {
      PyErr_SetString(PyExc_ValueError,
                      "BTOR2 export is only supported for SEC");
      return false;
    }
    if (!options.outputDirectory.empty()) {
      PyErr_SetString(PyExc_ValueError,
                      "output_dir is only supported for SEC");
      return false;
    }
  } else if (mode == "sec") {
    options.mode = KEPLER_FORMAL::BorrowedVerificationMode::SEC;
    if (options.internalRelationOptions.signalCorrespondenceStep == 0) {
      PyErr_SetString(PyExc_ValueError,
                      "signal_correspondence_step must be at least 1");
      return false;
    }
    if (!options.cnfExportPath.empty() || !options.poCnfExportPath.empty()) {
      PyErr_SetString(PyExc_ValueError,
                      "CNF export is only supported for LEC");
      return false;
    }
    if (options.exportSchematicTrace && options.outputDirectory.empty()) {
      PyErr_SetString(PyExc_ValueError,
                      "export_schematic_trace requires output_dir for SEC");
      return false;
    }
    if (resetRequested && options.secReset.cycles == 0) {
      PyErr_SetString(PyExc_ValueError,
                      "sec_reset_cycles must be a positive integer");
      return false;
    }
    if (resetRequested && options.secReset.ports.empty()) {
      PyErr_SetString(PyExc_ValueError,
                      "sec_reset_ports must list at least one reset port");
      return false;
    }
    if (options.btor2Export.dumpOnly && !options.btor2Export.enabled()) {
      PyErr_SetString(PyExc_ValueError,
                      "btor2_dump_only requires btor2_export_path");
      return false;
    }
  } else {
    PyErr_SetString(PyExc_ValueError, "mode must be 'lec' or 'sec'");
    return false;
  }
  if (!parseSolver(solver, options.solver) ||
      !parseSecEngine(secEngine, options.secEngine)) {
    return false;
  }
  if (secEncoding == "dual_rail_steady") {
    options.secEncoding = KEPLER_FORMAL::SEC::SecEncoding::DualRailSteady;
  } else if (secEncoding == "binary") {
    options.secEncoding = KEPLER_FORMAL::SEC::SecEncoding::Binary;
  } else {
    PyErr_SetString(PyExc_ValueError,
                    "sec_encoding must be 'dual_rail_steady' or 'binary'");
    return false;
  }
  return logLevelAllowed(options.logLevel);
}

bool parsePropertyOptions(PyObject *object,
                          KEPLER_FORMAL::BorrowedPropertyOptions &options) {
  static const std::unordered_set<std::string_view> allowedKeys = {
      "solver",           "max_k",       "sec_engine", "sec_reset_cycles",
      "sec_reset_ports",  "output_dir",  "cex_vcd_dir", "sources",
      "log_file",         "log_level",   "vacuity_query_limit",
      "max_cycles"};
  if (!optionNamesAllowed(object, "check_properties", allowedKeys)) {
    return false;
  }
  std::string solver = "kissat";
  std::string secEngine = "pdr";
  if (!dictionaryString(object, "solver", solver) ||
      !dictionaryString(object, "sec_engine", secEngine) ||
      !dictionarySize(object, "max_k", options.maxK) ||
      !dictionarySize(object, "max_cycles", options.maxCycles) ||
      !dictionarySize(object, "vacuity_query_limit",
                      options.vacuityQueryLimit) ||
      !dictionarySize(object, "sec_reset_cycles", options.reset.cycles) ||
      !dictionaryResetPorts(object, "sec_reset_ports", options.reset) ||
      !dictionaryString(object, "output_dir", options.outputDirectory, true) ||
      !dictionaryString(object, "cex_vcd_dir", options.waveformDirectory,
                        true) ||
      !dictionaryStrings(object, "sources", options.sources) ||
      !dictionaryString(object, "log_file", options.logFile, true) ||
      !dictionaryString(object, "log_level", options.logLevel, true)) {
    return false;
  }
  if ((options.reset.cycles == 0) != options.reset.ports.empty()) {
    PyErr_SetString(
        PyExc_ValueError,
        "sec_reset_cycles and sec_reset_ports must be given together");
    return false;
  }
  return parseSolver(solver, options.solver) &&
         parseSecEngine(secEngine, options.engine, /*ofProperties=*/true) &&
         logLevelAllowed(options.logLevel);
}

PyObject *propertiesToList(
    const KEPLER_FORMAL::SEC::PropertyCheckResult &properties) {
  OwnedPyObject list(
      PyList_New(static_cast<Py_ssize_t>(properties.properties.size())));
  if (list == nullptr) {
    return nullptr;
  }
  for (size_t index = 0; index < properties.properties.size(); ++index) {
    const auto &property = properties.properties[index];
    PyObject *entry = PyDict_New();
    if (entry == nullptr) {
      return nullptr;
    }
    // The list owns the entry from here on, also when a field fails.
    PyList_SET_ITEM(list.get(), static_cast<Py_ssize_t>(index), entry);
    PyObject *vacuous = Py_None;
    if (property.vacuous.has_value()) {
      vacuous = *property.vacuous ? Py_True : Py_False;
    }
    if (setDictItem(entry, "name",
                    PyUnicode_DecodeUTF8(property.name.data(),
                                         property.name.size(),
                                         "surrogateescape")) < 0 ||
        setDictItem(entry, "kind",
                    PyUnicode_FromString(KEPLER_FORMAL::SEC::propertyKindName(
                        property.kind))) < 0 ||
        setDictItem(entry, "status",
                    PyUnicode_FromString(KEPLER_FORMAL::SEC::propertyStatusName(
                        property.status))) < 0 ||
        setDictItem(entry, "source", optionalString(property.source)) < 0 ||
        setDictItem(entry, "bound", PyLong_FromSize_t(property.bound)) < 0 ||
        setDictItem(entry, "vacuous", Py_NewRef(vacuous)) < 0 ||
        setDictItem(entry, "detail", optionalString(property.detail)) < 0 ||
        setDictItem(entry, "waveform", optionalString(property.waveform)) < 0 ||
        setDictItem(entry, "testbench", optionalString(property.testbench)) <
            0 ||
        setDictItem(entry, "file_name", optionalString(property.fileName)) <
            0) {
      return nullptr;
    }
  }
  return list.release();
}

PyObject *fromNajaeda(PyObject *, PyObject *args) {
  if (!ensureGilEnabled()) {
    return nullptr;
  }
  PyObject *designOwner = nullptr;
  PyObject *sourceOwner = nullptr;
  if (!PyArg_ParseTuple(args, "O|O:from_najaeda", &designOwner,
                        &sourceOwner)) {
    return nullptr;
  }
  if (sourceOwner == nullptr) {
    sourceOwner = designOwner;
  }
  if (!KEPLER_FORMAL::validateNajaRuntime(PyExc_RuntimeError)) {
    return nullptr;
  }
  void *design = KEPLER_FORMAL::unwrapNajaDesign(designOwner);
  if (design == nullptr) {
    return nullptr;
  }
  auto *handle = reinterpret_cast<PyNativeDesign *>(
      nativeDesignType->tp_alloc(nativeDesignType, 0));
  if (handle == nullptr) {
    return nullptr;
  }
  handle->designOwner = Py_NewRef(designOwner);
  handle->sourceOwner = Py_NewRef(sourceOwner);
  handle->design = design;
  return reinterpret_cast<PyObject *>(handle);
}

naja::NL::SNLDesign *unwrapNativeDesign(PyObject *object, const char *label) {
  if (nativeDesignType == nullptr ||
      !PyObject_TypeCheck(object, nativeDesignType)) {
    PyErr_Format(PyExc_TypeError, "%s must be a NativeDesign", label);
    return nullptr;
  }
  auto *handle = reinterpret_cast<PyNativeDesign *>(object);
  void *current = KEPLER_FORMAL::unwrapNajaDesign(handle->designOwner);
  if (current == nullptr) {
    return nullptr;
  }
  if (current != handle->design) {
    PyErr_Format(PyExc_ReferenceError,
                 "%s no longer refers to the captured NajaEDA design", label);
    return nullptr;
  }
  return static_cast<naja::NL::SNLDesign *>(current);
}

PyObject *verifyDesigns(PyObject *, PyObject *args) {
  if (!ensureGilEnabled()) {
    return nullptr;
  }
  PyObject *firstObject = nullptr;
  PyObject *secondObject = nullptr;
  PyObject *optionObject = nullptr;
  if (!PyArg_ParseTuple(args, "OOO:verify_designs", &firstObject,
                        &secondObject, &optionObject)) {
    return nullptr;
  }
  KEPLER_FORMAL::BorrowedDesignOptions options;
  if (!parseBorrowedOptions(optionObject, options)) {
    return nullptr;
  }
  if (!KEPLER_FORMAL::validateNajaRuntime(PyExc_RuntimeError)) {
    return nullptr;
  }
  auto *first = unwrapNativeDesign(firstObject, "design1");
  if (first == nullptr) {
    return nullptr;
  }
  auto *second = unwrapNativeDesign(secondObject, "design2");
  if (second == nullptr) {
    return nullptr;
  }
  try {
    KEPLER_FORMAL::RunResult result;
    KEPLER_FORMAL::BorrowedCounterexample counterexample;
    KEPLER_FORMAL::verifyBorrowedDesigns(first, second, options, result,
                                         &counterexample);
    OwnedPyObject dictionary(resultToDictionary(result));
    OwnedPyObject mismatches(PyList_New(0));
    if (dictionary == nullptr || mismatches == nullptr) {
      return nullptr;
    }
    for (const auto &mismatch : counterexample.mismatches) {
      OwnedPyObject entry(Py_BuildValue(
          "(s#OO)", mismatch.signal.data(),
          static_cast<Py_ssize_t>(mismatch.signal.size()),
          mismatch.design0Value ? Py_True : Py_False,
          mismatch.design1Value ? Py_True : Py_False));
      if (entry == nullptr ||
          PyList_Append(mismatches.get(), entry.get()) < 0) {
        return nullptr;
      }
    }
    if (setDictItem(dictionary.get(), "mismatches", mismatches.release()) < 0 ||
        setDictItem(dictionary.get(), "waveform",
                    optionalString(counterexample.waveform)) < 0 ||
        setDictItem(dictionary.get(), "testbench",
                    optionalString(counterexample.testbench)) < 0 ||
        setDictItem(dictionary.get(), "output_dir",
                    optionalString(options.outputDirectory)) < 0) {
      return nullptr;
    }
    return dictionary.release();
  } catch (const std::exception &error) {
    PyErr_SetString(PyExc_RuntimeError, error.what());
    return nullptr;
  } catch (...) {
    PyErr_SetString(PyExc_RuntimeError,
                    "unknown native borrowed-design verification failure");
    return nullptr;
  }
}

PyObject *propertyCheckingAvailable(PyObject *, PyObject *) {
  return PyBool_FromLong(KEPLER_FORMAL::propertyCheckingAvailable() ? 1 : 0);
}

PyObject *checkProperties(PyObject *, PyObject *args) {
  if (!ensureGilEnabled()) {
    return nullptr;
  }
  PyObject *designObject = nullptr;
  PyObject *optionObject = nullptr;
  if (!PyArg_ParseTuple(args, "OO:check_properties", &designObject,
                        &optionObject)) {
    return nullptr;
  }
  KEPLER_FORMAL::BorrowedPropertyOptions options;
  if (!parsePropertyOptions(optionObject, options)) {
    return nullptr;
  }
  if (!KEPLER_FORMAL::validateNajaRuntime(PyExc_RuntimeError)) {
    return nullptr;
  }
  auto *design = unwrapNativeDesign(designObject, "design");
  if (design == nullptr) {
    return nullptr;
  }
  try {
    KEPLER_FORMAL::RunResult result;
    KEPLER_FORMAL::SEC::PropertyCheckResult properties;
    KEPLER_FORMAL::checkBorrowedProperties(design, options, properties, result);
    OwnedPyObject dictionary(resultToDictionary(result));
    if (dictionary == nullptr ||
        setDictItem(dictionary.get(), "properties",
                    propertiesToList(properties)) < 0 ||
        setDictItem(dictionary.get(), "output_dir",
                    optionalString(options.outputDirectory)) < 0) {
      return nullptr;
    }
    return dictionary.release();
  } catch (const std::exception &error) {
    PyErr_SetString(PyExc_RuntimeError, error.what());
    return nullptr;
  } catch (...) {
    PyErr_SetString(PyExc_RuntimeError,
                    "unknown native property checking failure");
    return nullptr;
  }
}

PyObject *version(PyObject *, PyObject *) {
  return PyUnicode_FromString(KEPLER_FORMAL_VERSION);
}

PyObject *gitHash(PyObject *, PyObject *) {
  return PyUnicode_FromString(KEPLER_FORMAL_GIT_HASH);
}

PyMethodDef methods[] = {
    {"from_najaeda", fromNajaeda, METH_VARARGS,
     "Capture a live NajaEDA SNLDesign without copying its native netlist."},
    {"verify_designs", verifyDesigns, METH_VARARGS,
     "Verify two captured NajaEDA designs without serialization or copying."},
    {"check_properties", checkProperties, METH_VARARGS,
     "Check the assertions of a captured NajaEDA design."},
    {"property_checking_available", propertyCheckingAvailable, METH_NOARGS,
     "Return whether this build can check properties."},
    {"get_version", version, METH_NOARGS, "Return the Kepler Formal version."},
    {"get_git_hash", gitHash, METH_NOARGS, "Return the build git hash."},
    {nullptr, nullptr, 0, nullptr},
};

PyModuleDef module = {
    PyModuleDef_HEAD_INIT,
    "_native",
    "Native Kepler Formal verification API.",
    -1,
    methods,
};

} // namespace

PyMODINIT_FUNC PyInit__native() {
  if (!KEPLER_FORMAL::validateNajaRuntime(PyExc_ImportError)) {
    return nullptr;
  }

  OwnedPyObject nativeDesign(PyType_FromSpec(&nativeDesignSpec));
  if (nativeDesign == nullptr) {
    return nullptr;
  }
  nativeDesignType = reinterpret_cast<PyTypeObject *>(nativeDesign.get());

  OwnedPyObject result(PyModule_Create(&module));
  if (result == nullptr) {
    nativeDesignType = nullptr;
    return nullptr;
  }
  if (PyModule_AddObjectRef(result.get(), "NativeDesign", nativeDesign.get()) < 0) {
    nativeDesignType = nullptr;
    return nullptr;
  }
  return result.release();
}
