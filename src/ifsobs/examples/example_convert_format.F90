program main

  ! This example program requires the name of an odb2 file to be supplied as an input argument.
  ! It then opens a dbase object based on this file, extracts the data into a dbase_view object
  ! and imports this into a newly created hdf5 dbase called "example.h5".

  use dbase_view_mod
  use dbase_factory_mod
 
  implicit none
 
  character(len=strlen)             :: filename
  type(dbase_factory)               :: db_factory
  class(dbase), pointer             :: indb => null()
  class(dbase), pointer             :: outdb => null()
  type(dbase_view)                  :: myview
  integer(kind=jpin)                :: rc
 
  ! Use a factory to create an input odb2 dbase object
  ! and an output hdf5 dbase object
  call db_factory%init("odb2")
  indb => db_factory%create_dbase(nproc=1,procid=1)
 
  call db_factory%init("hdf5")
  outdb => db_factory%create_dbase(nproc=1,procid=1)
 
  ! Open the input database "sample.odb"
  call get_command_argument(1,filename)
  rc = indb%open(filename,"r")
 
  ! Open the output ODB database (currently empty)
  rc = outdb%open("example.h5","new")
 
  ! Extract all data from the database into a dbase_view object
  rc = indb%export(myview)
 
  ! Put the data from the dbase_view object into the output database
  rc = outdb%import(myview)
 
  ! Close the databases
  rc = indb%close(save=.false.)
  rc = outdb%close(save=.true.)
 
  ! Tidy up
  call myview%destroy()
  call indb%destroy()
  call outdb%destroy()
  call db_factory%final()
 
end program main
