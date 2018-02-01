program main

  ! This example program requires the name of an odb2 file to be supplied as an input argument.
  ! It provides some simple examples of how to interact with a dbase_view in terms of observation reports and datums.
   
  use dbase_view_mod
  use dbase_factory_mod
 
  implicit none
 
  character(len=strlen)             :: filename
  type(dbase_factory)               :: db_factory
  class(dbase), pointer             :: mydb => null()
  type(dbase_view)                  :: myview
  integer(kind=jpin)                :: rc
  integer(kind=jpin)                :: i,i_report
  integer(kind=jpin)                :: j_datum, j_row
  real(kind=jprl), pointer          :: obsvalues(:)
  real(kind=jprl)                   :: myval
 
  ! Use a factory to create an odb2 dbase object
  ! Note that mydb is class(dbase) - the application doesn't know or care what specific type of dbase is being used
  call db_factory%init("odb2")
  mydb => db_factory%create_dbase(nproc=1,procid=1)
 
  ! Open the database e.g. "sample.odb"
  call get_command_argument(1,filename)
  rc = mydb%open(filename,"r")
 
  ! Extract all data from the database into a dbase_view object
  rc = mydb%export(myview)
 
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  ! 1. Set up the report-related indices 
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  call myview%setup_report_indices()

  write(0,*) "Number of rows in view    : ",myview%nrows
  write(0,*) "Number of reports in view : ",myview%nreports
  
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  ! 2. Loop over rows and get info on which report we are dealing with
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  do i=1,myview%nrows
     i_report = myview%report_number(i)          ! Row i is associated with report i_report
     j_datum  = myview%datum_number_in_report(i) ! j_datum describes the number of rows since the start of this report
  enddo
  
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  ! 3. Loop over reports and access info for just that report
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
 
  obsvalues => myview%get_column_ptr("obsvalue@body")

  ! Method 1: loop over reports and datum within each report

  do i_report = 1,myview%nreports
     do j_row = myview%report_start_row(i_report), myview%report_end_row(i_report)
        myval = obsvalues(j_row)
     enddo
  enddo

  ! Method 2: Access the values for the 5th report only using the report boundary info
  write(0,*) "Here are the observed values in the 5th report : ",obsvalues(myview%report_start_row(5):myview%report_end_row(5))

  ! Close the database
  rc = mydb%close(save=.false.)
 
  ! Tidy up
  call myview%destroy()
  call db_factory%final()
 
end program main
