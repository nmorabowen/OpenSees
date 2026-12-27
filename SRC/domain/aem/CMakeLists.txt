#==============================================================================
#
#        OpenSees -- Open System For Earthquake Engineering Simulation
#
#   Ladruno fork: ADR-310 AEM Domain-side helpers (P4b block-stress pass).
#==============================================================================
target_sources(OPS_Domain
    PRIVATE
      LadrunoAEMBlockStress.cpp
    PUBLIC
      LadrunoAEMBlockStress.h
)

target_include_directories(OPS_Domain PUBLIC ${CMAKE_CURRENT_LIST_DIR})
