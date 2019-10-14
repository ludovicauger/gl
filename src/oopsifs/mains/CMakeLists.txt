
# =========================  APPLICATIONS  ======================== #

ecbuild_add_executable( TARGET    ifs_forecast.x
                        SOURCES   ifsForecast.cc
                        LIBS      oopsifs
                        INCLUDES  ${OOPS_INCLUDE_DIRS} )

ecbuild_add_executable( TARGET    ifs4dvar.x
                        SOURCES   ifs4dvar.cc
                        LIBS      oopsifs
                        INCLUDES  ${OOPS_INCLUDE_DIRS} )

ecbuild_add_executable( TARGET    ifs_makeobs.x
                        SOURCES   ifsMakeObs.cc
                        LIBS      oopsifs
                        INCLUDES  ${OOPS_INCLUDE_DIRS} )

ecbuild_add_executable( TARGET    ifs_hofx.x
                        SOURCES   ifsHofX.cc
                        LIBS      oopsifs
                        INCLUDES  ${OOPS_INCLUDE_DIRS} )

if( ODB_FOUND )
  include( odb_link_schemas )
  foreach( target ifs_forecast.x ifs4dvar.x ifs_makeobs.x ifs_hofx.x )
    odb_link_schemas( ${target} ECMA CCMA )
  endforeach()
endif()

# ============================  TESTS  ============================ #

list( APPEND ifs_test_input
  testinput/interfaces.json
)

# Create Data directory for test input and symlink all files
file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/testinput)
foreach(FILENAME ${ifs_test_input})
    execute_process( COMMAND ${CMAKE_COMMAND} -E create_symlink
           ${PROJECT_SOURCE_DIR}/test/${FILENAME}
           ${CMAKE_CURRENT_BINARY_DIR}/${FILENAME} )
endforeach(FILENAME)

# Show in project
ecbuild_add_resources( TARGET   ifs_test_files
                       SOURCES_PACK
                       ${ifs_test_input}
                     )

# -------------------------------------------------------------------

# Test interface classes with IFS

ecbuild_add_test( TARGET test_ifs_geometry
                  SOURCES TestGeometry.cc
                  ARGS "testinput/interfaces.json"
                  LIBS    ${Boost_LIBRARIES} oopsifs )


#ecbuild_add_test( TARGET test_ifs_locations
#                  SOURCES TestLocations.cc
#                  ARGS "testinput/interfaces.json"
#                  LIBS    ifs ${Boost_LIBRARIES} )

ecbuild_add_test( TARGET test_ifs_variables
                  BOOST
                  MPI 4
                  SOURCES TestVariables.cc
                  ARGS "testinput/interfaces.json"
                  LIBS      oopsifs
                  INCLUDES  ${OOPS_INCLUDE_DIRS} )

ecbuild_add_test( TARGET test_ifs_state
                  SOURCES TestState.cc
                  MPI 4
                  ARGS "testinput/interfaces.json"
                  LIBS  ${Boost_LIBRARIES} oopsifs )

ecbuild_add_test( TARGET test_ifs_modelaux
                  SOURCES TestModelAuxControl.cc
                  MPI 4
                  ARGS "testinput/interfaces.json"
                  LIBS    ${Boost_LIBRARIES} oopsifs)


ecbuild_add_test( TARGET test_ifs_model
                  SOURCES TestModel.cc
                  MPI 4
                  ARGS "testinput/interfaces.json"
                  LIBS    ${Boost_LIBRARIES} oopsifs )

ecbuild_add_test( TARGET test_ifs_increment
                  SOURCES TestIncrement.cc
                  MPI 4
                  ARGS "testinput/interfaces.json"
                  LIBS    ${Boost_LIBRARIES} oopsifs )
#
#ecbuild_add_test( TARGET test_ifs_errorcovariance
#                  SOURCES TestErrorCovariance.cc
#                  ARGS "testinput/interfaces.json"
#                  LIBS    ifs ${Boost_LIBRARIES} )
#
#ecbuild_add_test( TARGET test_ifs_modelauxincrement
#                  SOURCES TestModelAuxIncrement.cc
#                  ARGS "testinput/interfaces.json"
#                  LIBS    ifs ${Boost_LIBRARIES} )
#
#ecbuild_add_test( TARGET test_ifs_modelauxcovariance
#                  SOURCES TestModelAuxCovariance.cc
#                  ARGS "testinput/interfaces.json"
#                  LIBS    ifs ${Boost_LIBRARIES} )
#
#ecbuild_add_test( TARGET test_ifs_linearmodel
#                  SOURCES TestLinearModel.cc
#                  ARGS "testinput/interfaces.json"
#                  LIBS    ifs ${Boost_LIBRARIES} )
#
#ecbuild_add_test( TARGET test_ifs_observationspace
#                  SOURCES TestObservationSpace.cc
#                  ARGS "testinput/interfaces.json"
#                  LIBS    ifs ${Boost_LIBRARIES} )
#
#ecbuild_add_test( TARGET test_ifs_obsvector
#                  SOURCES TestObsVector.cc
#                  ARGS "testinput/interfaces.json"
#                  LIBS    ifs ${Boost_LIBRARIES} )
#
#ecbuild_add_test( TARGET test_ifs_obserrorcovar
#                  SOURCES TestObsErrorCovariance.cc
#                  ARGS "testinput/interfaces.json"
#                  LIBS    ifs ${Boost_LIBRARIES} )
#
#ecbuild_add_test( TARGET test_ifs_obsaux
#                  SOURCES TestObsAuxControl.cc
#                  ARGS "testinput/interfaces.json"
#                  LIBS    ifs ${Boost_LIBRARIES} )
#
#ecbuild_add_test( TARGET test_ifs_obsauxincrement
#                  SOURCES TestObsAuxIncrement.cc
#                  ARGS "testinput/interfaces.json"
#                  LIBS    ifs ${Boost_LIBRARIES} )
#
#ecbuild_add_test( TARGET test_ifs_obsauxcovariance
#                  SOURCES TestObsAuxCovariance.cc
#                  ARGS "testinput/interfaces.json"
#                  LIBS    ifs ${Boost_LIBRARIES} )
#
#ecbuild_add_test( TARGET test_ifs_localization
#                  SOURCES TestLocalization.cc
#                  ARGS "testinput/interfaces.json"
#                  LIBS    ifs ${Boost_LIBRARIES} )
#
##ecbuild_add_test( TARGET test_ifs_op_obs.x
##                  SOURCES TestSuiteOpObs.cc
##                  ARGS "testinput/test_op_obs.json"
##                  LIBS    ifs ${Boost_LIBRARIES} )

# -------------------------------------------------------------------

