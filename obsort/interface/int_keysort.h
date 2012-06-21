      SUBROUTINE int_keysort(log_io, key, v, dim1_v, len_v,
     $     index_vector)
      implicit none
      integer, intent(in)       :: log_io, key
      integer, intent(in)       :: dim1_v, len_v
      integer, intent(inout)    :: v(:,:)
      integer, intent(inout), OPTIONAL :: index_vector(:)
      END SUBROUTINE int_keysort
