set(dbase_files
   dbase/ascii_dbase_mod.F90
   dbase/ifsobs_dbase_mod.F90
   dbase/dbase_factory_mod.F90
   dbase/dbase_mod.F90
   dbase/odb1_dbase_mod.F90
)

if(HAVE_ODB_API)
   list(APPEND dbase_files dbase/odb2_dbase_mod.F90)
   list(APPEND dbase_files dbase/odbserver_dbase_mod.F90)
endif()

if(HAVE_NETCDF)
   list(APPEND dbase_files dbase/netcdf_dbase_mod.F90)
endif()

if(HAVE_HDF5)
   list(APPEND dbase_files dbase/hdf_dbase_mod.F90)
endif()

set(dbase_files ${dbase_files} PARENT_SCOPE)

