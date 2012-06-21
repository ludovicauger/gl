      SUBROUTINE real_collect(log_io,
     $     v, dim1_v, len_v, 
     $     k_vstart, local_len_v,
     $     pseudo_root)
      implicit none
      integer, intent(in)    :: log_io, pseudo_root
      integer, intent(in)    :: dim1_v, len_v, k_vstart
      integer, intent(inout) :: local_len_v
      real,    intent(inout) :: v(dim1_v, len_v)
      END SUBROUTINE real_collect
