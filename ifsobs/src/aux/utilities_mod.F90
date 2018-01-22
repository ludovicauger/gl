module utilities_mod
   use dbase_kinds_mod

contains

   function float_equal(val1,val2) result(equal)
       ! Floating point value comparison function
       !  returns True if the values are close to each other
       implicit none
       real(kind=jprl)         :: val1
       real(kind=jprl)         :: val2
       logical                 :: equal
       real(kind=jprl)         :: tolerance = 0.01

       equal = .false.
       equal = (abs(val1-val2) < tolerance)

   end function float_equal


   function serialize_str_into_real(str) result(zbuf)
       character(len=*), intent(in)        :: str
       real(kind=jprl), allocatable        :: zbuf(:)
       character(len=:), allocatable       :: tmp_str
       integer(kind=jpin)                  :: nbytes
       integer(kind=jpin)                  :: nelements_required
       integer(kind=jpin)                  :: len_required
       integer(kind=jpin)                  :: i

       nbytes = len_trim(str)
       nelements_required = ceiling(real(nbytes,jprl)/real(jprl,jprl))

       ! Create temporary string with a length that is a multiple of jprl
       len_required = nelements_required * jprl
       allocate(character(len=len_required) :: tmp_str)

       ! Copy the string into the temporary string (padded with "")
       tmp_str(1:nbytes) = str(1:nbytes)
       do i=nbytes+1,len_required
         tmp_str(i:i) = ""
       enddo

       ! Copy of data into the buffer
       allocate(zbuf(nelements_required))
       zbuf = transfer(tmp_str,zbuf)

       deallocate(tmp_str)

   end function serialize_str_into_real

   function deserialize_str_from_real(zbuf) result(out_str)
       real(kind=jprl), allocatable :: zbuf(:)
       character(len=strlen)        :: out_str
       integer(kind=jpin)           :: len_buf

       out_str = ""

       len_buf = size(zbuf,dim=1)

       out_str(1:(len_buf*jprl)) = transfer(zbuf,out_str(1:(len_buf*jprl)))

   end function deserialize_str_from_real

   subroutine serialize_intarr_into_real(int_arr,zbuf)
       integer(kind=jpin), allocatable, intent(in)    :: int_arr(:)
       real(kind=jprl), allocatable, intent(out)      :: zbuf(:)
       integer(kind=jpin)                             :: n_elements

       ! How many elements in real array (zbuf) are needed
       !  to store the elements in integer array int_arr?
       n_elements = ceiling(real(size(int_arr)*jpin)/real(jprl))

       ! Copy the bytes across
       allocate(zbuf(n_elements+1))
       zbuf(:) = 0.0_jprl
       zbuf(1) = real(size(int_arr,dim=1),jprl)
       zbuf(2:) = transfer(int_arr,zbuf(2:))

   end subroutine serialize_intarr_into_real

   subroutine deserialize_intarr_from_real(zbuf,int_arr)
       real(kind=jprl), allocatable, intent(in)     :: zbuf(:)
       integer(kind=jpin), allocatable, intent(out) :: int_arr(:)
       integer(kind=jpin)                           :: isize
       integer(kind=jpin), allocatable              :: tmp_int(:)   
       integer(kind=jpin)                           :: required_size

       isize = nint(zbuf(1))
       if(mod(isize,2) /= 0.0_jprl)then
          required_size = isize + 1
       else
          required_size = isize
       endif

       allocate(tmp_int(required_size))   
       allocate(int_arr(isize))
       int_arr(:) = 0_jpin

       tmp_int(:) = transfer(zbuf(2:),tmp_int(:))
       int_arr(1:isize) = tmp_int(1:isize)
       deallocate(tmp_int)
 
   end subroutine deserialize_intarr_from_real


   subroutine pack_string_into_real(str,z)
     ! DEPRECATED : please use serialize_str_into_real
     implicit none

     character(len=strlen), intent(in)                   :: str
     real(kind=jprl), allocatable, intent(out)           :: z(:)
     integer(kind=jpin)                                  :: arr_size
     real(kind=jprl)                                     :: frac

     ! Calculate how many elements the real array needs
     ! to store all of the bytes in the character string 
     frac = real(strlen)/real(jprl)
     arr_size = int(frac)
     if(frac - floor(frac) > 0.) arr_size = arr_size + 1

     allocate(z(arr_size))

     ! Copy the data from the character string into the real array
     z(:) = transfer(str,z)

   end subroutine pack_string_into_real


   subroutine unpack_string_from_real(z,str)
     ! DEPRECATED : please use serialize_str_from_real
     implicit none

     real(kind=jprl), intent(in)        :: z(:)
     character(len=strlen), intent(out) :: str

     str = transfer(z(:),str)

   end subroutine unpack_string_from_real


end module utilities_mod
