set(aux_files
   aux/ascii_file_mod.F90
   aux/data_container_mod.F90
   aux/hash_map_mod.F90
   aux/ll_mod.F90
   aux/stats_aggregator_mod.F90
   aux/abstract_data_file_mod.F90
   aux/utilities_mod.F90
   aux/rle_compression_mod.F90
   aux/ifsobs_abort_mod.F90

)

if(HAVE_ECCODES)
   list(APPEND aux_files aux/bufr_file_mod.F90)
endif()

if(HAVE_NETCDF)
   list(APPEND aux_files aux/netcdf_file_mod.F90)
endif()

if(HAVE_HDF5)
   list(APPEND aux_files aux/hdf5_file_mod.F90)
endif()

set(aux_files ${aux_files} PARENT_SCOPE)

