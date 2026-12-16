#==============================================================================
# 
#        OpenSees -- Open System For Earthquake Engineering Simulation
#                Pacific Earthquake Engineering Research Center
#
#==============================================================================

target_sources(OPS_Recorder
    PRIVATE
      DamageRecorder.cpp
      DatastoreRecorder.cpp
      DriftRecorder.cpp
      ElementRecorder.cpp
      ElementRecorderRMS.cpp
      EnergyBalanceRecorder.cpp
      EnvelopeDriftRecorder.cpp
      EnvelopeElementRecorder.cpp
      EnvelopeNodeRecorder.cpp
      GSA_Recorder.cpp
      GmshRecorder.cpp
      MaxNodeDispRecorder.cpp
      NodeRecorder.cpp
      NodeRecorderRMS.cpp
      NormElementRecorder.cpp
      NormEnvelopeElementRecorder.cpp
      PatternRecorder.cpp
      PVDRecorder.cpp      
      Recorder.cpp
      RemoveRecorder.cpp
      VTK_Recorder.cpp
    PUBLIC
      DamageRecorder.h
      DatastoreRecorder.h
      DriftRecorder.h
      ElementRecorder.h
      ElementRecorderRMS.h
      EnergyBalanceRecorder.h
      EnvelopeDriftRecorder.h
      EnvelopeElementRecorder.h
      EnvelopeNodeRecorder.h
      GSA_Recorder.h
      GmshRecorder.h
      MaxNodeDispRecorder.h
      NodeRecorder.h
      NodeRecorderRMS.h
      NormElementRecorder.h
      NormEnvelopeElementRecorder.h
      PatternRecorder.h
      PVDRecorder.h      
      Recorder.h
      RemoveRecorder.h
      VTK_Recorder.h
)


if(HDF5_FOUND)
   if (HDF5_VERSION VERSION_GREATER_EQUAL 1.12.0)
      target_sources(OPS_Recorder
        PRIVATE
          MPCORecorder.cpp
          LadrunoRecorder.cpp
          LadrunoMonitorRecorder.cpp
          LadrunoMonitorSink.cpp
          Ladruno_NodeResults.cpp
          Ladruno_ElementResults.cpp
          Ladruno_DomainResults.cpp
          Ladruno_OverlayResults.cpp
          Ladruno_AEMResults.cpp
          Ladruno_Sinks.cpp
          Ladruno_ChunkCompress.cpp
          VTKHDF_Recorder.cpp
        PUBLIC
         MPCORecorder.h
         LadrunoRecorder.h
         LadrunoMonitorRecorder.h
         LadrunoMonitorSink.h
         Ladruno_Types.h
         Ladruno_Hdf5.h
         Ladruno_GuardLock.h
         Ladruno_ResultIO.h
         Ladruno_NodeResults.h
         Ladruno_ElementResults.h
         Ladruno_DomainResults.h
         Ladruno_OverlayResults.h
         Ladruno_AEMResults.h
         Ladruno_Sinks.h
         Ladruno_ChunkCompress.h
         EnergyBalanceKernel.h
         VTKHDF_Recorder.h
      )
      # Ladruno: off-thread chunk compression calls zlib directly (compress2).
      target_link_libraries(OPS_Recorder PRIVATE ZLIB::ZLIB)
   endif()
endif()

target_sources(OPS_Paraview
    PRIVATE
      PVDRecorder.cpp
    PUBLIC
      PVDRecorder.h
)

target_sources(OPS_Graphics
    PRIVATE
      AlgorithmIncrements.cpp
      FilePlotter.cpp
    PUBLIC
      AlgorithmIncrements.h
      FilePlotter.h
)

add_subdirectory(response)

