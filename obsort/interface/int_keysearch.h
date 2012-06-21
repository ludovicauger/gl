      SUBROUTINE int_keysearch(log_io, what, key,
     $     v, dim1_v, len_v,
     $     location,
     $     index_vector)
      implicit none
      integer, intent(in)  :: log_io, what, key
      integer, intent(in)  :: dim1_v, len_v
      integer, intent(in)  :: v(:,:)
      integer, intent(out) :: location
      integer, intent(in), OPTIONAL :: index_vector(:)
      END SUBROUTINE int_keysearch
