
find_package(XLFortranLibs)

set(CMAKE_EXE_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS} -b64 -bbigtoc -bmaxstack:0x8000000000" )

set(CMAKE_CXX_LINK_EXECUTABLE
    "mpCC_r <FLAGS> <CMAKE_CXX_LINK_FLAGS> <LINK_FLAGS> <OBJECTS> -o <TARGET> <LINK_LIBRARIES>")

ecbuild_add_executable( TARGET    ifs_forecast.x
                        SOURCES   ifsForecast.cc
                        LIBS      oopsifs ${XLFORTRAN_LIBRARIES}
                        INCLUDES  ${OOPS_INCLUDE_DIRS} )

ecbuild_add_executable( TARGET    ifs_ensemblefc.x
                        SOURCES   ifsEnsemble.cc
                        LIBS      oopsifs ${XLFORTRAN_LIBRARIES}
                        INCLUDES  ${OOPS_INCLUDE_DIRS} )

ecbuild_add_executable( TARGET    ifs4dvar.x
                        SOURCES   ifs4dvar.cc
                        LIBS      oopsifs ${XLFORTRAN_LIBRARIES}
                        INCLUDES  ${OOPS_INCLUDE_DIRS} )

ecbuild_add_executable( TARGET    ifs_makeobs.x
                        SOURCES   ifsMakeObs.cc
                        LIBS      oopsifs ${XLFORTRAN_LIBRARIES}
                        INCLUDES  ${OOPS_INCLUDE_DIRS} )

ecbuild_add_executable( TARGET    ifs_hofx.x
                        SOURCES   ifsHofX.cc
                        LIBS      oopsifs ${XLFORTRAN_LIBRARIES}
                        INCLUDES  ${OOPS_INCLUDE_DIRS} )

ecbuild_add_test( TARGET ifs_test.x
                  SOURCES ifsTest.cc
                  ARGS "${CMAKE_CURRENT_SOURCE_DIR}/../scripts/test.xml"
                  LIBS    oopsifs ${XLFORTRAN_LIBRARIES} )

