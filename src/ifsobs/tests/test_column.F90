program main
  use dbase_view_mod
  use dbase_kinds_mod
  use ifsobs_abort_mod

  implicit none

  type(column)                    :: my_column
  type(column)                    :: my_other_column
  real(kind=jprl), allocatable    :: zbuf(:)
  logical                         :: llfail
  type(column_data_container)     :: coldata_object
  type(column_data_container)     :: other_coldata_object
  real(kind=jprl), allocatable    :: in_data_real(:)
  real(kind=jprl), allocatable    :: out_data_real(:)
  integer(kind=jpin), allocatable :: in_data_int(:)
  integer(kind=jpin), allocatable :: out_data_int(:)

  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !
  ! 1. Test column_data_container type
  !
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! 
  write(0,*) 'Starting unit tests for column_data_container type:'

  !!!!!!!!!!!!!!!! REAL DATA !!!!!!!!!!!!!!!!!
  ! Prepare some input real data which compresses well
  allocate(in_data_real(10))
  in_data_real = (/2.,2.,2.,2.,2.,2.,2.,2.,2.,5./)

  ! Test %set_data and %get_data
  call coldata_object%set_data(in_data_real)
  call coldata_object%get_data(out_data_real)

  if(any(out_data_real /= in_data_real))then
     write(0,*) "Test FAIL: dbase_view_mod : column_data_container % set_data, get_data didn't work as expected with REAL data."
     write(0,*) "     Input array to %set_data()    : ",in_data_real(:)
     write(0,*) "     Output array from %get_data() : ",out_data_real(:)
     call ifsobs_abort()
  endif
  write(0,*) "      PASSED: dbase_view_mod : column_meta_data % set_data() and get_data() worked as expected with REAL data."

  deallocate(out_data_real)

  ! Test compression
  call coldata_object%compress()
  call coldata_object%decompress()
  call coldata_object%get_data(out_data_real)

  if(any(out_data_real /= in_data_real))then
     write(0,*) "Test FAIL: dbase_view_mod : column_data_container % compress(), decompress() didn't work as expected with REAL data."
     write(0,*) "     Input array prior to %compress()    : ",in_data_real(:)
     write(0,*) "     Output array after %decompress()    : ",out_data_real(:)
     call ifsobs_abort()
  endif
  write(0,*) "      PASSED: dbase_view_mod : column_meta_data % compress() and decompress() worked as expected with REAL data."

  deallocate(out_data_real)

  ! Test serialize and deserialize with uncompressed REAL data
  zbuf = coldata_object%serialize()
  call other_coldata_object%deserialize(zbuf)
  call other_coldata_object%get_data(out_data_real)

  if(any(out_data_real /= in_data_real))then
     write(0,*) "Test FAIL: dbase_view_mod : column_data_container % serialize(), deserialize() didn't work as expected with uncompressed REAL data."
     write(0,*) "     Input array                          : ",in_data_real(:)
     write(0,*) "     Output array after %deserialize()    : ",out_data_real(:)
     call ifsobs_abort()
  endif
  write(0,*) "      PASSED: dbase_view_mod : column_meta_data % serialize() and deserialize() worked as expected with uncompressed REAL data."
  call other_coldata_object%final()
  deallocate(out_data_real)
  deallocate(zbuf)

  ! Test serialize and deserialize with compressed REAL data
  call coldata_object%compress()

  zbuf = coldata_object%serialize()
  call other_coldata_object%deserialize(zbuf)
  call other_coldata_object%decompress()
  call other_coldata_object%get_data(out_data_real)
  if(any(out_data_real /= in_data_real))then
     write(0,*) "Test FAIL: dbase_view_mod : column_data_container % serialize(), deserialize() didn't work as expected with compressed REAL data."
     write(0,*) "     Input array                          : ",in_data_real(:)
     write(0,*) "     Output array after %deserialize()    : ",out_data_real(:)
     call ifsobs_abort()
  endif
  write(0,*) "      PASSED: dbase_view_mod : column_meta_data % serialize() and deserialize() worked as expected with compressed REAL data."

  call other_coldata_object%final()
  deallocate(out_data_real)

  deallocate(in_data_real)
  call coldata_object%final()

  deallocate(zbuf)

  !!!!!!!!!!!! INTEGER DATA !!!!!!!!!!!!!!!!
  ! Prepare some input int data which compresses well
  allocate(in_data_int(5))
  in_data_int = (/2,2,2,2,5/)

  ! Test %set_data and %get_data
  call coldata_object%set_data(in_data_int)
  call coldata_object%get_data(out_data_int)

  if(any(out_data_int /= in_data_int))then
     write(0,*) "Test FAIL: dbase_view_mod : column_data_container % set_data, get_data didn't work as expected with INTEGER data."
     write(0,*) "     Input array to %set_data()    : ",in_data_int(:)
     write(0,*) "     Output array from %get_data() : ",out_data_int(:)
     call ifsobs_abort()
  endif
  write(0,*) "      PASSED: dbase_view_mod : column_meta_data % set_data() and get_data() worked as expected with INTEGER data."
  deallocate(out_data_int)

  ! Test compression
  call coldata_object%compress()
  call coldata_object%decompress()
  call coldata_object%get_data(out_data_int)

  if(any(out_data_int /= in_data_int))then
     write(0,*) "Test FAIL: dbase_view_mod : column_data_container % compress(), decompress() didn't work as expected with INTEGER data."
     write(0,*) "     Input array prior to %compress()    : ",in_data_int(:)
     write(0,*) "     Output array after %decompress()    : ",out_data_int(:)
     call ifsobs_abort()
  endif
  write(0,*) "      PASSED: dbase_view_mod : column_meta_data % compress() and decompress() worked as expected with INTEGER data."

  deallocate(out_data_int)

  ! Test serialize and deserialize with uncompressed INTEGER data
  zbuf = coldata_object%serialize()
  call other_coldata_object%deserialize(zbuf)
  call other_coldata_object%get_data(out_data_int)

  if(any(out_data_int /= in_data_int))then
     write(0,*) "Test FAIL: dbase_view_mod : column_data_container % serialize(), deserialize() didn't work as expected with uncompressed INTEGER data."
     write(0,*) "     Input array                          : ",in_data_int(:)
     write(0,*) "     Output array after %deserialize()    : ",out_data_int(:)
     call ifsobs_abort()
  endif
  write(0,*) "      PASSED: dbase_view_mod : column_meta_data % serialize() and deserialize() worked as expected with uncompressed INTEGER data."
  call other_coldata_object%final()
  deallocate(out_data_int)
  deallocate(zbuf)

  ! Test serialize and deserialize with compressed INTEGER data
  call coldata_object%compress()

  zbuf = coldata_object%serialize()
  call other_coldata_object%deserialize(zbuf)
  call other_coldata_object%decompress()
  call other_coldata_object%get_data(out_data_int)
  if(any(out_data_int /= in_data_int))then
     write(0,*) "Test FAIL: dbase_view_mod : column_data_container % serialize(), deserialize() didn't work as expected with compressed INTEGER data."
     write(0,*) "     Input array                          : ",in_data_int(:)
     write(0,*) "     Output array after %deserialize()    : ",out_data_int(:)
     call ifsobs_abort()
  endif
  write(0,*) "      PASSED: dbase_view_mod : column_meta_data % serialize() and deserialize() worked as expected with compressed INTEGER data."

  call other_coldata_object%final()
  deallocate(out_data_int)

  deallocate(in_data_int)
  call coldata_object%final()
  deallocate(zbuf)

  ! Test compression for data that doesn't compress well
  ! Prepare some input int data which compresses well
  allocate(in_data_int(5))
  in_data_int = (/1,2,3,4,5/)

  call coldata_object%set_data(in_data_int)
  call coldata_object%compress()
  if(coldata_object%is_compressed)then
     write(0,*) "Test FAIL: dbase_view_mod : column_data_container % compress(), unexpected behaviour"
     write(0,*) "     Input array prior to %compress()    : ",in_data_int(:)
     write(0,*) "     As this doesn't compress well, expected container to remain uncompressed."
     write(0,*) "     column_data_container%is_compressed : ",coldata_object%is_compressed
     call ifsobs_abort()
  endif

  call coldata_object%decompress()
  call coldata_object%get_data(out_data_int)

  write(0,*) "      PASSED: dbase_view_mod : column_meta_data % compress() and decompress() worked as expected with data that doesn't compress well."

  deallocate(out_data_int)
  call coldata_object%final()

  write(0,*) 'COMPLETE: All dbase_view unit tests completed successfully.'

  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !
  ! 2. Test column type
  !
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! 

   llfail = .false.
   write(0,*) 'Starting : Unit tests for column type'

   my_column%name      = "seqno@hdr"
   my_column%data_type = ODB_TYPE_INT
   call my_column%data%set_data(in_data_int)

   ! 2.1 Test serialize() and deserialize()
   zbuf = my_column%serialize()

   call my_other_column%deserialize(zbuf)

   if(my_column%name /= my_other_column%name)           llfail = .true.
   if(my_column%data_type /= my_other_column%data_type) llfail = .true.
   
   if(llfail)then
      write(0,*) "Test FAIL - column % serialize() and %deserialize() not working as expected."
      write(0,*) "       Input %name       : ",trim(my_column%name)
      write(0,*) "       Input %data_type  : ",my_column%data_type
      write(0,*) "       Output %name      : ",trim(my_other_column%name)
      write(0,*) "       Output %data_type : ",my_other_column%data_type
      call ifsobs_abort()
   endif

   write(0,*) "      PASSED: column % serialize() and deserialize() working as expected"


   ! 2.2 Test copy_meta_from()

   ! set up some dummy column metadata which includes bitfield metadata
   my_column%name = "datum_status@body"
   my_column%table = "body"
   my_column%data_type = ODB_TYPE_BITFIELD
   my_column%bitfield_meta%name = "datum_status@body"
   allocate(my_column%bitfield_meta%members(2))
   my_column%bitfield_meta%members(1)%bitname = "active"
   my_column%bitfield_meta%members(1)%nbits   = 1
   my_column%bitfield_meta%members(2)%bitname = "passive"
   my_column%bitfield_meta%members(2)%nbits   = 2

   call my_other_column%copy_meta_from(my_column)

   if(.not.(my_column%bitfield_meta == my_other_column%bitfield_meta)) llfail = .true.
   if(my_column%name /= my_other_column%name)           llfail = .true.
   if(my_column%data_type /= my_other_column%data_type) llfail = .true.
   if(my_column%table     /= my_other_column%table)     llfail = .true.
  
   if(llfail)then
      write(0,*) "Test FAIL - column % copy_meta_from() did not work as expected."
      write(0,*) "     Input column meta data :"
      write(0,*) "                     %name      : ",trim(my_column%name)
      write(0,*) "                     %data_type : ",my_column%data_type
      write(0,*) "                     %table     : ",trim(my_column%table)
      write(0,*) "     Output column meta data :"
      write(0,*) "                     %name      : ",trim(my_other_column%name)
      write(0,*) "                     %data_type : ",my_other_column%data_type
      write(0,*) "                     %table     : ",trim(my_other_column%table)
      write(0,*) "      input%bitfield_meta == output%bitfield_meta = ",(my_column%bitfield_meta == my_other_column%bitfield_meta)
   endif
   
   write(0,*) "      PASSED: column % copy_meta_from() working as expected"

   deallocate(in_data_int)
   deallocate(zbuf)

end program main
