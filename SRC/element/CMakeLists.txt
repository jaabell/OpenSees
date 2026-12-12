#==============================================================================
# 
#        OpenSees -- Open System For Earthquake Engineering Simulation
#                Pacific Earthquake Engineering Research Center
#
#==============================================================================
#add_library(OPS_Element OBJECT)

target_sources(OPS_Element
    PRIVATE
      Element.cpp
      ElementalLoad.cpp
      WrapperElement.cpp
      #Information.cpp
    PUBLIC
      Element.h
      ElementalLoad.h
      WrapperElement.h
      #Information.h
)

target_sources(OPS_Utilities
    PRIVATE
      Information.cpp
    PUBLIC
      Information.h
)

target_include_directories(OPS_Element PUBLIC ${CMAKE_CURRENT_LIST_DIR})

add_subdirectory(fourNodeQuad)
add_subdirectory(bezierTriangle)
add_subdirectory(bezierTetrahedron)
add_subdirectory(solidTransformation) # Ladruno — solid geometry-method layer (linear/corot/finite)
add_subdirectory(ladrunoBrick) # Ladruno — unified hex element (classTag 33002)
add_subdirectory(ladrunoSolidShell) # Ladruno — 8-node ANS/EAS solid-shell (classTag 33020, ADR 66)
add_subdirectory(ladrunoIMKBeam) # Ladruno — concentrated-plasticity IMK beam (classTag 33003)
add_subdirectory(ladrunoEmbeddedRebar) # Ladruno — embedded-reinforcement coupling element (classTag 33005)
add_subdirectory(ladrunoEmbeddedNode) # Ladruno — general node-to-host coupling element (classTag 33006)
add_subdirectory(ladrunoPlane) # Ladruno — unified 2D continuum elements: LadrunoQuad 33007 / LadrunoCST 33008
add_subdirectory(ladrunoDistributingCoupling) # Ladruno — RBE3 / distributing-coupling element (classTag 33011)
add_subdirectory(ladrunoKinematicCoupling) # Ladruno — RBE2 / kinematic-coupling element (classTag 33012)
add_subdirectory(ladrunoRigidBody) # Ladruno — 6-DOF rigid-body element (classTag 33015, ADR 58)
add_subdirectory(ladrunoDispBeamColumn) # Ladruno — regularized disp-based fiber frame (classTag 33013)
add_subdirectory(ladrunoForceBeamColumn) # Ladruno — regularized force/flexibility-based fiber frame (classTag 33024/33025)
add_subdirectory(ladrunoUP) # Ladruno — Biot u-p saturated-porous continuum family: LadrunoUP 33017 (ADR 71)
add_subdirectory(ladrunoMembrane) # Ladruno — polygonal surface-to-frame load distribution & CST diaphragm: LadrunoMembrane 33022 (ADR 98)
add_subdirectory(ladrunoCPML) # Ladruno — unified 2D/3D C-PML wave absorbing element: LadrunoCPML 33023
add_subdirectory(ladrunoMPMPoint) # Ladruno WP-232f — mode-A MPM particle element: LadrunoMPMPoint 33026
add_subdirectory(ladrunoAEM) # Ladruno — Mode-A 2D Applied Element Method interface element: LadrunoAEMInterface2D 33027
add_subdirectory(twoNodeLink)
add_subdirectory(tetrahedron)
add_subdirectory(triangle)
add_subdirectory(shell)
add_subdirectory(brick)


add_subdirectory(zeroLength)

add_subdirectory(truss)
add_subdirectory(beam2d)
add_subdirectory(beam3d)
#add_subdirectory(beamWithHinges)

add_subdirectory(dispBeamColumn)
add_subdirectory(dispBeamColumnInt)
add_subdirectory(forceBeamColumn)
add_subdirectory(mixedBeamColumn)
add_subdirectory(elasticBeamColumn)
add_subdirectory(gradientInelasticBeamColumn)
add_subdirectory(updatedLagrangianBeamColumn)
add_subdirectory(nonlinearBeamColumn)

add_subdirectory(catenaryCable)
add_subdirectory(LHMYS)
add_subdirectory(PML)
add_subdirectory(RockingBC)
add_subdirectory(absorbentBoundaries)
add_subdirectory(adapter)
add_subdirectory(componentElement)

add_subdirectory(frictionBearing)
add_subdirectory(elastomericBearing)
add_subdirectory(generic)
add_subdirectory(joint)
add_subdirectory(surfaceLoad)

add_subdirectory(feap)

add_subdirectory(PFEMElement)
add_subdirectory(pipe)

add_subdirectory(mvlem)
add_subdirectory(pyMacro)
add_subdirectory(UP-ucsd)
add_subdirectory(UWelements)
add_subdirectory(HUelements)
add_subdirectory(XMUelements)
add_subdirectory(masonry)
add_subdirectory(CEqElement)

add_subdirectory(IGA)

add_subdirectory(mefi)
