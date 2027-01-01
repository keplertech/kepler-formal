# Copyright 2024-2026 keplertech.io
# SPDX-License-Identifier: Apache-2.0

add_library(kepler_sec STATIC
    export/SecBtor2Exporter.cpp
    common/BoolExprUtils.cpp
    common/ProofProblemDebug.cpp
    imc/CraigInterpolatingModelChecker.cpp
    imc/ExactInterpolantSynthesizer.cpp
    imc/IMCEngine.cpp
    kinduction/KInductionEngine.cpp
    kinduction/OutputBatching.cpp
    model/SecNetlistChecks.cpp
    model/ClockLevels.cpp
    model/SequentialDesignModel.cpp
    model/StatefulCellDecomposition.cpp
    pdr/PDREngine.cpp
    proof/CombinationalCheck.cpp
    proof/DualRailEncoding.cpp
    proof/InternalRelations.cpp
    proof/SignalCorrespondence.cpp
    proof/StartState.cpp
    proof/StateSignalCorrespondence.cpp
    proof/ProofEngineShared.cpp
    proof/TransitionExprResolver.cpp
    kinduction/BaseCaseSolver.cpp
    kinduction/InductionStepSolver.cpp
    kinduction/SatEncoding.cpp
    strategy/SequentialEquivalenceStrategy.cpp
    property/PropertyCheckStrategy.cpp
    property/PropertyExpression.cpp
    property/PropertyWaveform.cpp
    property/RegisterEvents.cpp
)

target_include_directories(kepler_sec PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})
target_link_libraries(kepler_sec
    PUBLIC
      formal_strategies
      kepler_clocks
      kepler_config
      formal_structures
      naja_dnl
      naja_nl
      kissat
      cadical
)

# Reads the assertions the SystemVerilog frontend captured. It needs the
# frontend and its parser, which the core proof library must not depend on.
add_library(kepler_sva STATIC property/SvaPropertyTranslator.cpp)
target_link_libraries(kepler_sva PUBLIC kepler_sec naja_snl_systemverilog)
