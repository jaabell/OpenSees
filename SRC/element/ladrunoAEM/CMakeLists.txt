#==============================================================================
#
#        OpenSees -- Open System For Earthquake Engineering Simulation
#                Pacific Earthquake Engineering Research Center
#
#==============================================================================
# LadrunoAEMInterface2D — Mode-A 2-node 6-DOF Applied Element Method (AEM)
# spring-interface element (Ladruno fork).
target_sources(OPS_Element
    PRIVATE
    LadrunoAEMInterface2D.cpp
    OPS_LadrunoAEMInterface2D.cpp
    PUBLIC
    LadrunoAEMInterface2D.h
    LadrunoAEMKernel2D.h
)

target_include_directories(OPS_Element PUBLIC ${CMAKE_CURRENT_LIST_DIR})
