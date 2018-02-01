program main

  ! This example program requires the name of an odb2 file to be supplied as an input argument.
  ! It provides some simple examples of how to access and modify the data within that database.
   
  use dbase_view_mod
  use dbase_factory_mod
 
  implicit none
 
  character(len=strlen)             :: filename
  type(dbase_factory)               :: db_factory
  class(dbase), pointer             :: mydb => null()
  type(dbase_view)                  :: myview
  real(kind=jprl), pointer          :: seqno_vals(:)
  real(kind=jprl), allocatable      :: real_arr(:)
  real(kind=jprl)                   :: myval
  integer(kind=jpin), allocatable   :: int_arr(:)
  integer(kind=jpin)                :: rc
  integer(kind=jpin)                :: i,irow,idx
 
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
  ! 1. Examine the content of the dbase_view object
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  print*, 'nRows    : ',myview%nrows
  print*, 'nColumns : ',myview%ncols
   
  ! Print out column names and types
  do i=1,myview%ncols
     print*, trim(myview%columns(i)%name), myview%columns(i)%data_type
  enddo

  ! Print a summary of the data
  call myview%print_summary()
 
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  ! 2. Access and modify data using a pointer to a column
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
 
  ! Get a pointer to the seqno@hdr column
  seqno_vals => myview%get_column_ptr("seqno@hdr")
 
  ! Data in the seqno@hdr column of the dbase_view object (myview) can now be accessed and modified using this pointer
  print*, seqno_vals(:)
 
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  ! 3. Copy data out of a dbase_view
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  allocate(real_arr(myview%nrows))
  real_arr(:) = myview%copy_column_real("obsvalue@body")  ! output to real array
  allocate(int_arr(myview%nrows))
  int_arr(:)  = myview%copy_column_int("seqno@hdr")      ! output data is cast to integers
 
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  ! 4. Access and modify data using a getter/setter functions
  !    WARNING: this approach can be slow in performance critical loops
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
 
  !  Find index of "lat@hdr" column
  idx = myview%get_column_index("obsvalue@body")
 
  do irow=1,myview%nrows
   
     ! Getting data:
      
     ! Use getter function specifying column name directly
     ! (Note: this can be slow if within a performance critical loop)
     myval = myview%get_value("obsvalue@body",irow)
 
     ! Alternatively, if you already know the index of the required column then specify that
     ! -this is much faster
     myval = myview%get_value("",irow,icol=idx)
 
     ! Setting data:
     rc = myview%set_value("obsvalue@body",irow,myval*0.1)
 
  enddo
 
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  ! 5. Reset all data to appropriate missing data values
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  call myview%fill_mdi()
 
  ! Close the database
  rc = mydb%close(save=.false.)
 
  ! Tidy up
  call myview%destroy()
  call db_factory%final()
 
  deallocate(real_arr)
  deallocate(int_arr)
 
end program main
