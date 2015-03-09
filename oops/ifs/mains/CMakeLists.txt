
ecbuild_add_executable( TARGET    ifs_forecast.x
                        SOURCES   ifsForecast.cc
                        LIBS      oopsifs
                        INCLUDES  ${OOPS_INCLUDE_DIRS} )

ecbuild_add_executable( TARGET    ifs_ensemblefc.x
                        SOURCES   ifsEnsemble.cc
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

ecbuild_add_test( TARGET ifs_test.x
                  SOURCES ifsTest.cc
                  ARGS "${CMAKE_CURRENT_SOURCE_DIR}/../scripts/test.xml"
                  LIBS    oopsifs ${Boost_LIBRARIES} )

