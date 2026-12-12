#==============================================================================
#
#        OpenSees -- Open System For Earthquake Engineering Simulation
#                Pacific Earthquake Engineering Research Center
#
#==============================================================================
# LadrunoAEMPattern -- Mode-F LoadPattern-hosted explicit 2D AEM collapse engine.
#   PATTERN_TAG_LadrunoAEM = 33028. A LoadPattern subclass owning the 2D rigid
#   blocks, bonded spring interfaces (LadrunoAEMKernel2D.h) and open-universe
#   rigid-block contact engine (LadrunoAEMContact2DKernel.h); driven by the
#   `aem` command (one LadrunoCommandTable.h row).
target_sources(OPS_Domain
    PRIVATE
    LadrunoAEMPattern.cpp
    LadrunoAEMPattern3D.cpp
    LadrunoAEMIO.cpp
    OPS_LadrunoAEM.cpp
    PUBLIC
    LadrunoAEMPattern.h
    LadrunoAEMPattern3D.h
    LadrunoAEMIO.h
)

target_include_directories(OPS_Domain
    PUBLIC
    ${CMAKE_CURRENT_LIST_DIR}
    ${CMAKE_CURRENT_LIST_DIR}/../../../element/ladrunoAEM
    ${CMAKE_CURRENT_LIST_DIR}/../../aem
)
