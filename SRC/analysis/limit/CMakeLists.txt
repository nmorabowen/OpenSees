#==============================================================================
#
#        OpenSees -- Open System For Earthquake Engineering Simulation
#                Pacific Earthquake Engineering Research Center
#
#==============================================================================
# The limit-analysis engine (Ladruno fork, WP-237f, ADR 237): the `limitAnalysis` command (one LadrunoCommandTable.h
# row). The kernel, the strength registry, the problem and the assembler have no OpenSees type; LadrunoLimitIO.cpp is the
# only file that knows HDF5, and OPS_LadrunoLimit.cpp the only one that knows the interpreter.
# See Ladruno_implementation/237_ladruno_limit_analysis_guide.md.
target_sources(OPS_Analysis
    PRIVATE
    LadrunoLimitProblem.cpp         # Ladruno (WP-237f): the record of contract 15.2, its refusals and its hash
    LadrunoLimitAssembler.cpp       # Ladruno (WP-237f): the conic programs of contract 15.4
    LadrunoLimitIO.cpp              # Ladruno (WP-237f): .la.h5 reader, .program.h5 writer
    OPS_LadrunoLimit.cpp            # Ladruno (WP-237f): the `limitAnalysis` command
    PUBLIC
    LadrunoLimitKernel.h
    LadrunoLimitStrength.h
    LadrunoLimitSha256.h
    LadrunoLimitProblem.h
    LadrunoLimitAssembler.h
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
