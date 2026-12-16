#==============================================================================
#
#        OpenSees -- Open System For Earthquake Engineering Simulation
#                Pacific Earthquake Engineering Research Center
#
#==============================================================================
# LadrunoMPMSeamTie — the FE–MPM seam tie of mode A (Ladruno fork, WP-232n).
#   ELE_TAG_LadrunoMPMSeamTie = 33029. One element per tied FE node: a penalty
#   (or augmented-Lagrangian) tie between the FE node and its kept support grid
#   nodes, re-pointed every step by the MPM host (SRC/domain/pattern/ladrunoMPM).
#   Not user-creatable (`mpm seam` is the surface). See tests/mpm_seam_interface.md.
target_sources(OPS_Element
    PRIVATE
    LadrunoMPMSeamTie.cpp
    PUBLIC
    LadrunoMPMSeamTie.h
)

target_include_directories(OPS_Element PUBLIC ${CMAKE_CURRENT_LIST_DIR})
