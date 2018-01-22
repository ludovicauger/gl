program main

  ! This example program creates a new dbase_view and populates it with data 
  ! It then exports the view into an output dbase which is stored to disk.

  use dbase_view_mod
  use dbase_factory_mod
 
  implicit none
 
  type(dbase_factory)               :: db_factory
  class(dbase), pointer             :: mydb => null()
  integer(kind=jpin), parameter     :: ncols = 4
  character(len=strlen)             :: colnames(ncols)
  type(dbase_view)                  :: myview
  integer(kind=jpin)                :: rc
  integer(kind=jpin)                :: i
  integer(kind=jpin)                :: idx

  ! Create a view from scratch
  colnames(1) = "seqno@hdr"
  colnames(2) = "lat@hdr"
  colnames(3) = "lon@hdr"
  colnames(4) = "obsvalue@body"

  rc = myview%set_colnames(colnames)
  rc = myview%set_coltypes((/ODB_TYPE_INT,ODB_TYPE_DOUBLE,ODB_TYPE_DOUBLE,ODB_TYPE_DOUBLE/))
  rc = myview%set_nrows(5)

  ! Fill with missing values
  call myview%fill_mdi()

  ! Set some values in the obsvalue@body column
  idx = myview%get_column_index("obsvalue@body")
  do i=1,myview%nrows
     rc = myview%set_value("",i,273.15_jprl,icol=idx)
  enddo

  ! Print a summary of the view
  call myview%print_summary()
 
  ! Use a factory to create an odb2 dbase object
  ! Note that mydb is class(dbase) - the application doesn't know or care what type of dbase (e.g. odb1_dbase, odb2_dbase) is being used
  ! The underlying database can be changed with minimal modifications to the application.
  call db_factory%init("odb2")
  mydb => db_factory%create_dbase(nproc=1,procid=1)
 
  ! Open the database e.g. sample.odb
  rc = mydb%open("example_new.odb","n")
 
  ! Import the data into the database
  rc = mydb%import(myview)
 
  ! Close the database
  rc = mydb%close(save=.true.)
 
  ! Tidy up
  call myview%destroy()
  call mydb%destroy()
  call db_factory%final()
 
end program main
