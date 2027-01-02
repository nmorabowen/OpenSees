#==============================================================================
#
#        OpenSees -- Open System For Earthquake Engineering Simulation
#                Pacific Earthquake Engineering Research Center
#
#==============================================================================
# The limit-analysis engine (Ladruno fork, WP-237f, ADR 237): the `limitAnalysis` command (one LadrunoCommandTable.h
# row). Only OPS_LadrunoLimit.cpp knows the interpreter, only LadrunoLimitIO.cpp HDF5 (and classTags.h), and only
# LadrunoLimitSolver.cpp loads a library. No conic solver is linked: LadrunoLimitAdapter.h is the C interface of one.
# See Ladruno_implementation/237_ladruno_limit_analysis_guide.md.
target_sources(OPS_Analysis
    PRIVATE
    LadrunoLimitProblem.cpp         # Ladruno (WP-237f): the record of contract 15.2, its refusals and its hash
    LadrunoLimitAssembler.cpp       # Ladruno (WP-237f): the conic programs of contract 15.4
    LadrunoLimitResult.cpp          # Ladruno (WP-237f): the result record of contract 15.3 and its hash
    LadrunoLimitLower.cpp           # Ladruno (WP-237f): units, tests and interior field of a Lower
    LadrunoLimitSolver.cpp          # Ladruno (WP-237f): loads a solver adapter at run time, settings, statuses
    LadrunoLimitIO.cpp              # Ladruno (WP-237f): .la.h5 reader, .program.h5 and .ladruno writers
    OPS_LadrunoLimit.cpp            # Ladruno (WP-237f): the `limitAnalysis` command
    PUBLIC
    LadrunoLimitKernel.h
    LadrunoLimitStrength.h
    LadrunoLimitSha256.h
    LadrunoLimitProblem.h
    LadrunoLimitAssembler.h
    LadrunoLimitRecord.h
    LadrunoLimitResult.h
    LadrunoLimitLower.h
    LadrunoLimitAdapter.h
    LadrunoLimitSolver.h
    LadrunoLimitIO.h
)

target_include_directories(OPS_Analysis PUBLIC ${CMAKE_CURRENT_LIST_DIR})

# The contract fixes the normal of a symmetry set bit for bit (section 5), and a tangent basis depends on which component
# of a normal is the smallest. A fused multiply-add would change both, so contraction is off on GCC and Clang, as for the
# MPM sources. MSVC's /fp:precise does not contract.
if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang" AND CMAKE_VERSION VERSION_GREATER_EQUAL 3.18)
  set_property(SOURCE LadrunoLimitProblem.cpp LadrunoLimitAssembler.cpp TARGET_DIRECTORY OPS_Analysis
               APPEND PROPERTY COMPILE_OPTIONS "-ffp-contract=off")
endif()
