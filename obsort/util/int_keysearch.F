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
! === END OF INTERFACE BLOCK ===

      INTERFACE
#include "endrun.h"
      END INTERFACE

      integer k, low, high, value

      if (key < 1 .or. key > dim1_v) then
         write(log_io,*)
     $        "*** Error in INT_KEYSEARCH: KEY must be within 1 and ",
     $        dim1_v  
         call endrun
      endif

      if (present(index_vector)) then
         write(log_io,*)
     $   "*** Error in INT_KEYSEARCH: Searching via index-vector "//
     $   "not implemented yet"
         call endrun
      endif

      location = 0

      low  = 1
      high = len_v

      LOOP: do
         value = v(key, low)
         if (what < value) exit LOOP
         value = v(key, high)
         if (what > value) exit LOOP

         if (low < high) then
            k = (high + low)/2
         elseif (low == high) then
            k = low
         else
            exit LOOP
         endif

         value = v(key, k)

         if (what == value) then
            location = k
            exit LOOP
         elseif (what < value) then
            high = k-1
         else
            low  = k+1
         endif
      enddo LOOP

      return

      END SUBROUTINE int_keysearch




