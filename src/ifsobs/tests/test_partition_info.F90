program main

use ascii_dbase_mod
use dbase_mod
use dbase_kinds_mod

implicit none

type(ascii_dbase)               :: mydb
type(ascii_dbase)               :: mydb2
real(kind=jprl),allocatable     :: z(:)
integer(kind=jpin), parameter   :: npartitions = 5
integer(kind=jpin)              :: i
logical                         :: llfail

llfail = .false.

write(0,*) 'Starting : Unit tests for partition_info serialise and deserialise'

! Setup some partition info
call mydb%set_npools(npartitions)
mydb%partition_info%filenames(1) = "Hello"
mydb%partition_info%filenames(2) = "Bob"

! Serialise the data
z = mydb%partition_info%serialise()

! Deserialise it into another partition_info object
call mydb2%partition_info%deserialise(z)

! Check that the two are identical
do i=1,npartitions
  if(mydb%partition_info%partition_ids(i) /= mydb2%partition_info%partition_ids(i))    llfail = .true.
  if(mydb%partition_info%filenames(i)     /= mydb2%partition_info%filenames(i))        llfail = .true.
  
  if(llfail)then
     write(0,*) 'Test FAIL: the output from partition_info deserialise did not exactly match the input to serialise.'
     write(0,*) '           Original partition id : ',mydb%partition_info%partition_ids(i)
     write(0,*) '                New partition id : ',mydb2%partition_info%partition_ids(i)
     write(0,*) '               Original filename : "',trim(mydb%partition_info%filenames(i)),'"'
     write(0,*) '                    New filename : "',trim(mydb2%partition_info%filenames(i)),'"'
     call ifsobs_abort()
  endif

  write(0,*) "        Output from deserialise: ", mydb2%partition_info%partition_ids(i), trim(mydb2%partition_info%filenames(i))

enddo

write(0,*) '      PASSED: successfully serialised and deserialised partition_info data structure.'

deallocate(z)

end program main
