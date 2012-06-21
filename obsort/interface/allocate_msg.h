      SUBROUTINE allocate_msg(
     $     log_io,
     $     array_name,its_bytelen,its_size,its_shape)
      implicit none
      integer, intent(in)       :: log_io
      character*(*), intent(in) :: array_name
      integer      , intent(in) :: its_bytelen
      integer      , intent(in) :: its_size
      integer      , intent(in) :: its_shape(:)
      END SUBROUTINE allocate_msg
