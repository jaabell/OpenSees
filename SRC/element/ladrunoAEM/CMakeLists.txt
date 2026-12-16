#==============================================================================
#
#        OpenSees -- Open System For Earthquake Engineering Simulation
#                Pacific Earthquake Engineering Research Center
#
#==============================================================================
# LadrunoAEMInterface2D / 3D — Mode-A 2-node Applied Element Method (AEM)
# spring-interface elements (2D 6-DOF and 3D SE(3) 12-DOF, Ladruno fork).
target_sources(OPS_Element
    PRIVATE
    LadrunoAEMInterface2D.cpp
    OPS_LadrunoAEMInterface2D.cpp
    LadrunoAEMInterface3D.cpp
    OPS_LadrunoAEMInterface3D.cpp
    PUBLIC
    LadrunoAEMInterface2D.h
    LadrunoAEMKernel2D.h
    LadrunoAEMInterface3D.h
    LadrunoAEMKernel3D.h
)

target_include_directories(OPS_Element PUBLIC ${CMAKE_CURRENT_LIST_DIR})
