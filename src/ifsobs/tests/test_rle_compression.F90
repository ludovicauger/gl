program main

   use dbase_kinds_mod
   use rle_compression_mod
   use ifsobs_abort_mod

   implicit none

   real(kind=jprl), allocatable       :: in_data_real(:)
   real(kind=jprl), allocatable       :: out_data_real(:)
   integer(kind=jpin), allocatable    :: in_data_int(:)
   integer(kind=jpin), allocatable    :: out_data_int(:)
   type(rle_data)                     :: compressed_data
   type(rle_data)                     :: other_compressed_data
   logical                            :: llfail
   real(kind=jprl), allocatable       :: zbuf(:)

   write(0,*) 'Starting : Unit tests for Run Length Encoding compression module (rle_compression_mod)'

   llfail = .false.

   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   ! 1. Test with real array
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   ! Create some dummy data with repeated values
   allocate(in_data_real(6))
   in_data_real(1) = 5.0_jprl
   in_data_real(2) = 6.2_jprl
   in_data_real(3) = 6.2_jprl
   in_data_real(4) = 6.2_jprl
   in_data_real(5) = 1.0_jprl
   in_data_real(6) = 1.0_jprl

   ! Make a compressed representation of the data (stored within compressed_data)
   call compressed_data%compress(in_data_real)

   ! Decompress the data
   call compressed_data%decompress(out_data_real)

   ! Check that the output and input are identical
   if( size(out_data_real,dim=1) /= size(in_data_real,dim=1)) llfail = .true.
   
   if(llfail)then
      write(0,*) "TEST FAIL: output from rle_data % decompress() was not identical to the input to %compress() for REAL data"
      write(0,*) "           Input to %compress()      : ",in_data_real(:)
      write(0,*) "           Output from %decompress() : ",out_data_real(:)
      call ifsobs_abort()
   endif
  
   if(any(out_data_real /= in_data_real)) llfail = .true.
   if(llfail)then
      write(0,*) "TEST FAIL: output from rle_data % decompress() was not identical to the input to %compress() for REAL data"
      write(0,*) "           Input to %compress()      : ",in_data_real(:)
      write(0,*) "           Output from %decompress() : ",out_data_real(:)
      call ifsobs_abort()
   endif

   write(0,*) "      PASSED: succesfully compressed and decompressed a real array."
   write(0,*) "          Input  : ",in_data_real(:)
   write(0,*) "          Output : ",out_data_real(:)

   ! Test serialize and deserialize
   call compressed_data%serialize(zbuf)
   call other_compressed_data%deserialize(zbuf)

   deallocate(out_data_real)
   call other_compressed_data%decompress(out_data_real)
   if(any(out_data_real /= in_data_real)) llfail = .true.
   if(llfail)then
      write(0,*) "TEST FAIL: output from rle_data % deserialize was not identical to the input to %serialize() for REAL data"
      write(0,*) "           Original input that was compressed and input to serialize()  : ",in_data_real(:)
      write(0,*) "           Output from %decompress() after deserialize()                : ",out_data_real(:)
      call ifsobs_abort()
   endif

   write(0,*) "      PASSED: succesfully serialized and deserialized a rle_data object with REAL data."
   write(0,*) "          Input  : ",in_data_real(:)
   write(0,*) "          zbuf   : ",zbuf(:)
   write(0,*) "          Output : ",out_data_real(:)

   ! Test an edge case with 1-element array
   call compressed_data%final()
   deallocate(in_data_real)
   deallocate(out_data_real)
   allocate(in_data_real(1))
   in_data_real(1) = 5.3_jprl
   call compressed_data%compress(in_data_real)
   call compressed_data%decompress(out_data_real)

   if(any(out_data_real /= in_data_real)) llfail = .true.
   if(llfail)then
      write(0,*) "TEST FAIL: Single element array test ; output from rle_data %decompress() was not identical to the input to %compress() for REAL data"
      write(0,*) "           Input to %compress()      : ",in_data_real(:)
      write(0,*) "           Output from %decompress() : ",out_data_real(:)
      call ifsobs_abort()
   endif

   write(0,*) "      PASSED: succesfully compressed and decompressed a single element real array."
   write(0,*) "          Input  : ",in_data_real(:)
   write(0,*) "          Output : ",out_data_real(:)
 

   ! Tidy up
   call compressed_data%final()
   call other_compressed_data%final()
   deallocate(in_data_real)
   deallocate(out_data_real)
   deallocate(zbuf)


   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   ! 2. Test with integer array
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   ! Create some dummy data with repeated values
   allocate(in_data_int(6))
   in_data_int(:) = 0_jpin
   in_data_int(1) = 5_jpin
   in_data_int(2) = 6_jpin
   in_data_int(3) = 6_jpin
   in_data_int(4) = 6_jpin
   in_data_int(5) = 1_jpin
   in_data_int(6) = 1_jpin

   ! Make a compressed representation of the data (stored within compressed_data)
   call compressed_data%compress(in_data_int)

   ! Decompress the data
   call compressed_data%decompress(out_data_int)

   ! Check that the output and input are identical
   if( size(out_data_int,dim=1) /= size(in_data_int,dim=1)) llfail = .true.

   if(llfail)then
      write(0,*) "TEST FAIL: output from rle_data % decompress() was not identical to the input to %compress() for INTEGER data"
      write(0,*) "           Input to %compress()      : ",in_data_int(:)
      write(0,*) "           Output from %decompress() : ",out_data_int(:)
      call ifsobs_abort()
   endif

   if(any(out_data_int /= in_data_int)) llfail = .true.
   if(llfail)then
      write(0,*) "TEST FAIL: output from rle_data % decompress() was not identical to the input to %compress() for INTEGER data"
      write(0,*) "           Input to %compress()      : ",in_data_int(:)
      write(0,*) "           Output from %decompress() : ",out_data_int(:)
      call ifsobs_abort()
   endif

   write(0,*) "      PASSED: succesfully compressed and decompressed a integer array."
   write(0,*) "          Input  : ",in_data_int(:)
   write(0,*) "          Output : ",out_data_int(:)

   ! Test serialize and deserialize
   call compressed_data%serialize(zbuf)
   call other_compressed_data%deserialize(zbuf)

   deallocate(out_data_int)
   call other_compressed_data%decompress(out_data_int)

   if(any(out_data_int /= in_data_int)) llfail = .true.
   if(llfail)then
      write(0,*) "TEST FAIL: output from rle_data % deserialize was not identical to the input to %serialize() for INTEGER data"
      write(0,*) "           Original input that was compressed and input to serialize()  : ",in_data_int(:)
      write(0,*) "           Output from %decompress() after deserialize()                : ",out_data_int(:)
      call ifsobs_abort()
   endif

   write(0,*) "      PASSED: succesfully serialized and deserialized a rle_data object with INTEGER data."
   write(0,*) "          Input  : ",in_data_int(:)
   write(0,*) "          zbuf   : ",zbuf(:)
   write(0,*) "          Output : ",out_data_int(:)

   ! Tidy up
   call compressed_data%final()
   call other_compressed_data%final()
   deallocate(in_data_int)
   deallocate(out_data_int)
   deallocate(zbuf)

end program main
