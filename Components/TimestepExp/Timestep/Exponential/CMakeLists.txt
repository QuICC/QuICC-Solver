quicc_target_sources(${QUICC_CURRENT_COMPONENT_LIB} ${QUICC_CMAKE_SRC_VISIBILITY}
  AugmentedJacobianFunctor.cpp
  BuildTimestepMatrix.cpp
  Factory.cpp
  EpirkConfig.cpp
  ExpEuler.cpp
  ExpSrRk3.cpp
  ExpSrRk4.cpp
  HighamExponential.cpp
  RuntimeStatistics.cpp
  )

add_subdirectory(Functors)
