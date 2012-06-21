      SUBROUTINE real_global(
     $     operation, log_io, 
     $     v, len_v,
     $     pseudo_root)
      implicit none
      integer,       intent(in)     :: log_io, len_v
      character*(*), intent(in)     :: operation
      real,          intent(inout)  :: v(len_v)
      integer,       intent(in)     :: pseudo_root
      END SUBROUTINE real_global
