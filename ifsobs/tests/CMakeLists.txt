ecbuild_add_executable(TARGET                    test_ll
                       SOURCES                   test_ll.F90
                       LIBS                      ${REQD_LIBS}
                       CONDITION                 HAVE_FORTRAN)

ecbuild_add_executable(TARGET                    test_hash_map
                       SOURCES                   test_hash_map.F90
                       LIBS                      ${REQD_LIBS}
                       CONDITION                 HAVE_FORTRAN)

ecbuild_add_executable(TARGET                    test_stats_aggregator
                       SOURCES                   test_stats_aggregator.F90
                       LIBS                      ${REQD_LIBS}
                       CONDITION                 HAVE_FORTRAN)

ecbuild_add_executable(TARGET                    test_rle_compression
                       SOURCES                   test_rle_compression.F90
                       LIBS                      ${REQD_LIBS}
                       CONDITION                 HAVE_FORTRAN)

ecbuild_add_executable(TARGET                    test_bitfield
                       INCLUDES                  ${ODB_INCLUDE_DIRS}
                       SOURCES                   test_bitfield.F90
                       LIBS                      ${REQD_LIBS}
                       CONDITION                 HAVE_FORTRAN)

ecbuild_add_executable(TARGET                    test_column
                       INCLUDES                  ${ODB_INCLUDE_DIRS}
                       SOURCES                   test_column.F90
                       LIBS                      ${REQD_LIBS}
                       CONDITION                 HAVE_FORTRAN)

ecbuild_add_executable(TARGET                    test_dbase_view
                       INCLUDES                  ${ODB_INCLUDE_DIRS}
                       SOURCES                   test_dbase_view.F90
                       LIBS                      ${REQD_LIBS}
                       CONDITION                 HAVE_FORTRAN AND HAVE_ODB_API)

ecbuild_add_executable(TARGET                    test_dbase
                       INCLUDES                  ${ODB_INCLUDE_DIRS}
                       SOURCES                   test_dbase.F90
                       LIBS                      ${REQD_LIBS}
                       CONDITION                 HAVE_FORTRAN)

ecbuild_add_executable(TARGET                    test_partition_info
                       INCLUDES                  ${ODB_INCLUDE_DIRS}
                       SOURCES                   test_partition_info.F90
                       LIBS                      ${REQD_LIBS}
                       CONDITION                 HAVE_FORTRAN)

ecbuild_add_executable(TARGET                    test_dbase_performance
                       INCLUDES                  ${ODB_INCLUDE_DIRS}
                       SOURCES                   test_dbase_performance.F90
                       LIBS                      ${REQD_LIBS}
                       CONDITION                 HAVE_FORTRAN AND HAVE_ODB_API)

ecbuild_add_executable(TARGET                    test_performance
                       INCLUDES                  ${ODB_INCLUDE_DIRS}
                       SOURCES                   test_performance.F90
                       LIBS                      ${REQD_LIBS}
                       CONDITION                 HAVE_FORTRAN)

ecbuild_add_executable(TARGET                    test_performance_mp
                       INCLUDES                  ${ODB_INCLUDE_DIRS}
                       SOURCES                   test_performance_mp.F90
                       LIBS                      ${REQD_LIBS}
                       CONDITION                 HAVE_FORTRAN)

ecbuild_add_executable(TARGET                    test_overhead_odb1
                       INCLUDES                  ${ODB_INCLUDE_DIRS}
                       SOURCES                   test_overhead_odb1.F90
                       LIBS                      ${REQD_LIBS}
                       CONDITION                 HAVE_FORTRAN AND ODB_FOUND)

ecbuild_add_executable(TARGET                    test_overhead_odb2
                       INCLUDES                  ${ODB_INCLUDE_DIRS} ${ODB_API_INCLUDE_DIRS}
                       SOURCES                   test_overhead_odb2.F90
                       LIBS                      ${REQD_LIBS}
                       CONDITION                 HAVE_FORTRAN AND HAVE_ODB_API)

ecbuild_add_executable(TARGET                    test_netcdf_file_mod
                       SOURCES                   test_netcdf_file_mod.F90
                       LIBS                      ${REQD_LIBS}
                       CONDITION                 HAVE_FORTRAN AND HAVE_NETCDF)

ecbuild_add_executable(TARGET                    test_bufr_file_mod
                       SOURCES                   test_bufr_file_mod.F90
                       LIBS                      ${REQD_LIBS}
                       CONDITION                 HAVE_FORTRAN AND HAVE_ECCODES)

ecbuild_add_executable(TARGET                    test_hdf5_file_mod
                       SOURCES                   test_hdf5_file_mod.F90
                       LIBS                      ${REQD_LIBS}
                       CONDITION                 HAVE_FORTRAN AND HAVE_HDF5)

ecbuild_add_executable(TARGET                    test_cope_demo
                       INCLUDES                  ${ODB_INCLUDE_DIRS}
                       SOURCES                   test_cope_demo.F90
                       LIBS                      ${REQD_LIBS}
                       CONDITION                 HAVE_FORTRAN AND ODB_FOUND)

ecbuild_add_executable(TARGET                    test_parallel_ifsobs
                       INCLUDES                  ${ODB_INCLUDE_DIRS}
                       SOURCES                   test_parallel_ifsobs.F90
                       LIBS                      ${REQD_LIBS}
                       CONDITION                 HAVE_FORTRAN AND ODB_FOUND)

ecbuild_add_executable(TARGET                    test_parallel_distribute
                       INCLUDES                  ${ODB_INCLUDE_DIRS}
                       SOURCES                   test_parallel_distribute.F90
                       LIBS                      ${REQD_LIBS}
                       CONDITION                 HAVE_FORTRAN AND HAVE_ODB_API AND ODB_FOUND)

ecbuild_add_executable(TARGET                    test_cope_repartitioning
                       INCLUDES                  ${ODB_INCLUDE_DIRS}
                       SOURCES                   test_cope_repartitioning.F90
                       LIBS                      ${REQD_LIBS}
                       CONDITION                 HAVE_FORTRAN AND ODB_FOUND)

# Link odb schemas for executables you want to run with odb1
if(HAVE_FORTRAN AND ODB_FOUND)
    include(odb_link_schemas)
    odb_link_schemas(test_dbase_view ${ODB_SCHEMAS})
    odb_link_schemas(test_dbase ${ODB_SCHEMAS})
    odb_link_schemas(test_dbase_performance ${ODB_SCHEMAS})
    odb_link_schemas(test_performance ${ODB_SCHEMAS})
    odb_link_schemas(test_performance_mp ${ODB_SCHEMAS})
    odb_link_schemas(test_overhead_odb1 ${ODB_SCHEMAS})
    odb_link_schemas(test_overhead_odb2 ${ODB_SCHEMAS})
    odb_link_schemas(test_cope_demo ${ODB_SCHEMAS})
    odb_link_schemas(test_cope_repartitioning ${ODB_SCHEMAS})
endif()

set( test_environment
  PATH=${CMAKE_BINARY_DIR}/bin:${CMAKE_CURRENT_SOURCE_DIR}:$ENV{PATH}:${ODB_PATH}/bin
  )

configure_file( ${CMAKE_CURRENT_SOURCE_DIR}/data/sample.txt sample.txt COPYONLY)
configure_file( ${CMAKE_CURRENT_SOURCE_DIR}/data/sample.odb sample.odb COPYONLY)
configure_file( ${CMAKE_CURRENT_SOURCE_DIR}/data/sample.h5 sample.h5 COPYONLY)
configure_file( ${CMAKE_CURRENT_SOURCE_DIR}/data/sample.nc sample.nc COPYONLY)
configure_file( ${CMAKE_CURRENT_SOURCE_DIR}/data/gpsro_sample.odb gpsro_sample.odb COPYONLY)
configure_file( ${CMAKE_CURRENT_SOURCE_DIR}/data/robody.sql robody.sql COPYONLY)
configure_file( ${CMAKE_CURRENT_SOURCE_DIR}/data/test_map_dbase_mapping.dat test_map_dbase_mapping.dat COPYONLY)
configure_file( ${CMAKE_CURRENT_SOURCE_DIR}/data/nc_sample_map_dbase.cdl nc_sample_map_dbase.cdl COPYONLY)
configure_file( ${CMAKE_CURRENT_SOURCE_DIR}/data/test_map_dbase_output.odb test_map_dbase_output.odb COPYONLY)
configure_file( ${CMAKE_CURRENT_SOURCE_DIR}/data/nctest.cdl nctest.cdl COPYONLY)
configure_file( ${CMAKE_CURRENT_SOURCE_DIR}/data/test_hdf5_file_mod_sample.h5 test_hdf5_file_mod_sample.h5 COPYONLY)
configure_file( ${CMAKE_CURRENT_SOURCE_DIR}/data/test_cope_populate_server.ecml test_cope_populate_server.ecml COPYONLY)
configure_file( ${CMAKE_CURRENT_SOURCE_DIR}/test_parallel_ifsobs.sh test_parallel_ifsobs.sh COPYONLY)
configure_file( ${CMAKE_CURRENT_SOURCE_DIR}/test_parallel_distribute.sh test_parallel_distribute.sh COPYONLY)
configure_file( ${CMAKE_CURRENT_SOURCE_DIR}/data/synop_multi.bufr synop_multi.bufr COPYONLY)
configure_file( ${CMAKE_CURRENT_SOURCE_DIR}/data/synop_multi_subset.bufr synop_multi_subset.bufr COPYONLY)
configure_file( ${CMAKE_CURRENT_SOURCE_DIR}/data/test_map_dbase_bufr_output.odb test_map_dbase_bufr_output.odb COPYONLY)
configure_file( ${CMAKE_CURRENT_SOURCE_DIR}/data/test_map_dbase_bufr_mapping.dat test_map_dbase_bufr_mapping.dat COPYONLY)
configure_file( ${CMAKE_CURRENT_SOURCE_DIR}/data/cope_demo_filelist.txt cope_demo_filelist.txt COPYONLY)
if(HAVE_PARALLEL_TESTS)
  list( APPEND test_environment
  mpiexec=mpiexec\ -np\ 1
  )
endif()

# If ECMA schema is found then run odb1 tests 
list (FIND ODB_SCHEMAS "ECMA" _index)
if (${_index} GREATER -1)
  set(DO_ODB1_TESTS 1)
endif()


# Ensure valgrind works on applications run within test scripts
set(MEMORYCHECK_COMMAND_OPTIONS "--trace-children=yes --leak-check=full --log-file=valgrind.%p.log --show-reachable=no --show-possibly-lost=no --track-origins=yes")
include(CTest)

ecbuild_add_test( TARGET test_ll
    COMMAND test_ll
    CONDITION HAVE_FORTRAN )

ecbuild_add_test( TARGET test_hash_map
    COMMAND test_hash_map
    CONDITION HAVE_FORTRAN )

ecbuild_add_test( TARGET test_stats_aggregator
    COMMAND test_stats_aggregator
    CONDITION HAVE_FORTRAN )

ecbuild_add_test( TARGET test_rle_compression
    COMMAND test_rle_compression
    CONDITION HAVE_FORTRAN )

ecbuild_add_test( TARGET test_bitfield
    COMMAND test_bitfield
    CONDITION HAVE_FORTRAN )

ecbuild_add_test( TARGET test_column
    COMMAND test_column
    ENVIRONMENT ${test_environment} DR_HOOK_NOT_MPI=1
    CONDITION HAVE_ODB_API )

ecbuild_add_test( TARGET test_dbase_view
    COMMAND test_dbase_view
    ENVIRONMENT ${test_environment} DR_HOOK_NOT_MPI=1
    CONDITION HAVE_ODB_API )

ecbuild_add_test( TARGET test_dbase_odb2
    COMMAND test_dbase
    ARGS  -i test.odb -f odb2
    CONDITION HAVE_ODB_API )

ecbuild_add_test( TARGET test_dbase_hdf
    COMMAND test_dbase
    ARGS  -i test.h5 -f hdf
    CONDITION HAVE_ODB_API AND HAVE_HDF5)

ecbuild_add_test( TARGET test_dbase_netcdf
    COMMAND test_dbase
    ARGS  -i test.nc -f netcdf
    CONDITION HAVE_ODB_API AND HAVE_NETCDF)

ecbuild_add_test( TARGET test_dbase_ascii
    COMMAND test_dbase
    ARGS  -i test.txt -f ascii
    CONDITION HAVE_FORTRAN)

ecbuild_add_test( TARGET test_dbase_ifsobs
    COMMAND test_dbase
    ARGS  -i test.iobs -f ifsobs
    CONDITION HAVE_FORTRAN)

ecbuild_add_test( TARGET test_dbase_odb1
    COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/test_dbase_odb1.sh
    ENVIRONMENT ${test_environment}
    CONDITION HAVE_FORTRAN AND ODB_FOUND AND DO_ODB1_TESTS )

ecbuild_add_test( TARGET test_dbase_performance_odb2
    COMMAND test_dbase_performance
    ARGS  -o tp.odb -f odb2
    CONDITION HAVE_ODB_API AND HAVE_PERFORMANCE_TESTS )

ecbuild_add_test( TARGET test_dbase_performance_hdf
    COMMAND test_dbase_performance
    ARGS  -o tp.h5 -f h5
    CONDITION HAVE_ODB_API AND HAVE_HDF5 AND HAVE_PERFORMANCE_TESTS )

ecbuild_add_test( TARGET test_dbase_performance_nc
    COMMAND test_dbase_performance
    ARGS  -o tp.nc -f nc
    CONDITION HAVE_ODB_API AND HAVE_NETCDF AND HAVE_PERFORMANCE_TESTS )

ecbuild_add_test( TARGET test_dbase_performance_ascii
    COMMAND test_dbase_performance
    ARGS  -o tp.txt -f ascii 
    CONDITION HAVE_ODB_API AND HAVE_PERFORMANCE_TESTS )

ecbuild_add_test( TARGET test_dbase_performance_iobs
    COMMAND test_dbase_performance
    ARGS  -o tp.iobs -f iobs 
    CONDITION HAVE_ODB_API AND HAVE_PERFORMANCE_TESTS )

ecbuild_add_test( TARGET test_dbase_performance_odb1
    COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/test_dbase_performance_odb1.sh
    ENVIRONMENT ${test_environment}
    CONDITION HAVE_ODB_API AND HAVE_FORTRAN AND HAVE_PERFORMANCE_TESTS AND ODB_FOUND AND DO_ODB1_TESTS )

ecbuild_add_test( TARGET test_partition_info
    COMMAND test_partition_info
    CONDITION HAVE_FORTRAN )

ecbuild_add_test( TARGET test_parallel_ifsobs
    COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/test_parallel_ifsobs.sh
    ENVIRONMENT ${test_environment}
    CONDITION HAVE_FORTRAN AND ODB_FOUND AND HAVE_PARALLEL_TESTS)

ecbuild_add_test( TARGET test_parallel_distribute
    COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/test_parallel_distribute.sh
    ENVIRONMENT ${test_environment}
    CONDITION HAVE_FORTRAN AND ODB_FOUND AND HAVE_PARALLEL_TESTS)

ecbuild_add_test( TARGET test_convert_dbase_odb1
    COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/test_convert_dbase_odb1.sh
    ENVIRONMENT ${test_environment}
    CONDITION ODB_FOUND AND DO_ODB1_TESTS )

ecbuild_add_test( TARGET test_convert_dbase_odb2
    COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/test_convert_dbase_odb2.sh
    ENVIRONMENT ${test_environment}
    CONDITION HAVE_ODB_API )

ecbuild_add_test( TARGET test_convert_dbase_hdf5
    COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/test_convert_dbase_hdf5.sh
    ENVIRONMENT ${test_environment}
    CONDITION HAVE_HDF5 AND HAVE_ODB_API)

ecbuild_add_test( TARGET test_convert_dbase_nc
    COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/test_convert_dbase_nc.sh
    ENVIRONMENT ${test_environment}
    CONDITION HAVE_NETCDF AND HAVE_ODB_API)

ecbuild_add_test( TARGET test_filter_dbase
    COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/test_filter_dbase.sh
    ENVIRONMENT ${test_environment}
    CONDITION HAVE_ODB_API )

ecbuild_add_test( TARGET test_cat_dbase
    COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/test_cat_dbase.sh
    ENVIRONMENT ${test_environment}
    CONDITION HAVE_ODB_API )

ecbuild_add_test( TARGET test_map_dbase_nc
    COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/test_map_dbase.sh
    ENVIRONMENT ${test_environment}
    CONDITION HAVE_NETCDF AND HAVE_ODB_API)

ecbuild_add_test( TARGET test_map_dbase_bufr
    COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/test_map_dbase_bufr.sh
    ENVIRONMENT ${test_environment}
    CONDITION HAVE_ECCODES AND HAVE_ODB_API)

ecbuild_add_test( TARGET test_partition_dbase_serial
    COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/test_partition_dbase_serial.sh
    ENVIRONMENT ${test_environment}
    CONDITION HAVE_ODB_API )

ecbuild_add_test( TARGET test_partition_dbase_parallel
    COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/test_partition_dbase_parallel.sh
    ENVIRONMENT ${test_environment}
    CONDITION HAVE_FORTRAN AND HAVE_ODB_API AND HAVE_PARALLEL_TESTS)

ecbuild_add_test( TARGET test_netcdf_file_mod
    COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/test_netcdf_file_mod.sh
    ENVIRONMENT ${test_environment}
    CONDITION HAVE_NETCDF )

ecbuild_add_test( TARGET test_bufr_file_mod
    COMMAND test_bufr_file_mod
    ENVIRONMENT ${test_environment}
    CONDITION HAVE_ECCODES )

ecbuild_add_test( TARGET test_hdf5_file_mod
    COMMAND test_hdf5_file_mod
    ENVIRONMENT ${test_environment}
    CONDITION HAVE_HDF5 )

# Get IASI sample data
ecbuild_get_test_multidata( TARGET  get_iasi_sample_data
                       NAMES  iasi_sample.odb ECMA.iasi.tar.gz 
                       DIRNAME odb_api/tests   # override default which would have looked in ifsobs directory
                       NOCHECK )

ecbuild_add_test( TARGET test_cope_repartitioning
    COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/test_cope_repartitioning.sh
    ENVIRONMENT ${test_environment}
    TEST_DEPENDS get_iasi_sample_data
    CONDITION ODB_FOUND AND DO_ODB1_TESTS AND HAVE_ODB_API)

ecbuild_add_test( TARGET test_cope_repartitioning_parallel
    COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/test_cope_repartitioning_parallel.sh
    ENVIRONMENT ${test_environment}
    TEST_DEPENDS get_iasi_sample_data
    CONDITION ODB_FOUND AND DO_ODB1_TESTS AND HAVE_ODB_API AND HAVE_PARALLEL_TESTS)


#ecbuild_add_test( TARGET test_cope_demonstrator
#    COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/test_cope_demonstrator.sh
#    ENVIRONMENT ${test_environment}
#    TEST_DEPENDS get_iasi_sample_data
#    CONDITION ODB_FOUND AND DO_ODB1_TESTS AND HAVE_ODB_API)

# Performance tests
ecbuild_add_test( TARGET test_performance_odb1
    COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/test_performance_odb1.sh
    ENVIRONMENT ${test_environment}
    TEST_DEPENDS get_iasi_sample_data
    CONDITION ODB_FOUND AND DO_ODB1_TESTS AND HAVE_PERFORMANCE_TESTS )

ecbuild_add_test( TARGET test_performance_odb2
    COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/test_performance_odb2.sh
    ENVIRONMENT ${test_environment}
    TEST_DEPENDS get_iasi_sample_data
    CONDITION HAVE_ODB_API AND HAVE_PERFORMANCE_TESTS )

ecbuild_add_test( TARGET test_overhead_odb1
    COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/test_overhead_odb1.sh
    ENVIRONMENT ${test_environment}
    TEST_DEPENDS get_iasi_sample_data
    CONDITION ODB_FOUND AND DO_ODB1_TESTS AND HAVE_PERFORMANCE_TESTS )


ecbuild_add_test( TARGET test_overhead_odb2
    COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/test_overhead_odb2.sh
    ENVIRONMENT ${test_environment}
    TEST_DEPENDS get_iasi_sample_data
    CONDITION HAVE_ODB_API AND HAVE_PERFORMANCE_TESTS )

ecbuild_add_test( TARGET test_performance_odb1_mp
    COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/test_performance_mp_odb1.sh
    ENVIRONMENT ${test_environment}
    TEST_DEPENDS get_iasi_sample_data
    CONDITION ODB_FOUND AND DO_ODB1_TESTS AND HAVE_PERFORMANCE_TESTS )


