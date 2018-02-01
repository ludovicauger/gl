add_subdirectory( dbase_view )
add_subdirectory( dbase )
add_subdirectory( misc )
add_subdirectory( aux )
add_subdirectory( tools )
add_subdirectory( include )
add_subdirectory( parallel )

add_definitions(-DHAVE_ODB1)

if(HAVE_ODB_API)
   add_definitions(-DHAVE_ODB2)
endif()

if(HAVE_NETCDF)
   add_definitions(-DHAVE_NETCDF)
endif()

if(HAVE_HDF5)
   add_definitions(-DHAVE_HDF5)
endif()

if(HAVE_ECCODES)
   add_definitions(-DHAVE_ECCODES)
endif()


ecbuild_add_library(TARGET            ifsobs
                    CONDITION         HAVE_FORTRAN AND ODB_FOUND
                    PRIVATE_INCLUDES  ${ODB_INCLUDE_DIRS} ${ODB_API_INCLUDE_DIRS} ${NETCDF_INCLUDE_DIRS} ${HDF5_INCLUDE_DIRS} ${ECCODES_INCLUDE_DIRS} include
                    LIBS              ${REQD_LIBS_NO_IFSOBS}
                    SOURCES           ${aux_files} ${dbase_view_files} ${dbase_files} ${parallel_files} ${misc_files})

ecbuild_add_executable(TARGET                    convert_dbase
                       INCLUDES                  ${ODB_INCLUDE_DIRS}
                       SOURCES                   tools/convert_dbase.F90
                       LIBS                      ${REQD_LIBS}
                       CONDITION                 HAVE_FORTRAN)

ecbuild_add_executable(TARGET                    map_dbase
                       INCLUDES                  ${ODB_INCLUDE_DIRS}
                       SOURCES                   tools/map_dbase.F90
                       LIBS                      ${REQD_LIBS}
                       CONDITION                 HAVE_FORTRAN)

ecbuild_add_executable(TARGET                    filter_dbase
                       INCLUDES                  ${ODB_INCLUDE_DIRS}
                       SOURCES                   tools/filter_dbase.F90
                       LIBS                      ${REQD_LIBS}
                       CONDITION                 HAVE_FORTRAN)

ecbuild_add_executable(TARGET                    partition_dbase
                       INCLUDES                  ${ODB_INCLUDE_DIRS}
                       SOURCES                   tools/partition_dbase.F90
                       LIBS                      ${REQD_LIBS}
                       CONDITION                 HAVE_FORTRAN)

ecbuild_add_executable(TARGET                    cat_dbase
                       INCLUDES                  ${ODB_INCLUDE_DIRS}
                       SOURCES                   tools/cat_dbase.F90
                       LIBS                      ${REQD_LIBS}
                       CONDITION                 HAVE_FORTRAN)

ecbuild_add_executable(TARGET                    superob_dbase
                       INCLUDES                  ${ODB_INCLUDE_DIRS}
                       SOURCES                   tools/superob_dbase.F90
                       LIBS                      ${REQD_LIBS}
                       CONDITION                 HAVE_FORTRAN)

ecbuild_add_executable(TARGET                    iobs_count_message
                       SOURCES                   tools/iobs_count_message.F90
                       LIBS                      ${REQD_LIBS}
                       CONDITION                 HAVE_FORTRAN)

ecbuild_add_executable(TARGET                    iobs_count
                       SOURCES                   tools/iobs_count.F90
                       LIBS                      ${REQD_LIBS}
                       CONDITION                 HAVE_FORTRAN)

ecbuild_add_executable(TARGET                    iobs_header
                       SOURCES                   tools/iobs_header.F90
                       LIBS                      ${REQD_LIBS}
                       CONDITION                 HAVE_FORTRAN)

#install( FILES ${CMAKE_BINARY_DIR}/include/
#                     DESTINATION ${INSTALL_INCLUDE_DIR} )

if(HAVE_FORTRAN AND ODB_FOUND)
    include(odb_link_schemas)
    odb_link_schemas(convert_dbase ${ODB_SCHEMAS})
    odb_link_schemas(map_dbase ${ODB_SCHEMAS})
    odb_link_schemas(filter_dbase ${ODB_SCHEMAS})
    odb_link_schemas(partition_dbase ${ODB_SCHEMAS})
    odb_link_schemas(cat_dbase ${ODB_SCHEMAS})
    odb_link_schemas(superob_dbase ${ODB_SCHEMAS})
endif()

configure_file(use_ifsobs.sh.in ${CMAKE_BINARY_DIR}/bin/use_ifsobs.sh @ONLY)
install(PROGRAMS ${CMAKE_BINARY_DIR}/bin/use_ifsobs.sh DESTINATION bin)
