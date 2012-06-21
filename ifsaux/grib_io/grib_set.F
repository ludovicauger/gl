      SUBROUTINE grib_set(what, kvec, nvec)
      implicit none

      character*(*), intent(in) :: what
      integer, intent(in)       :: nvec, kvec(nvec)
! === END OF INTERFACE BLOCK ===

#include "grib_internal.h"
      integer j, idgl

      if (nvec <= 0) return

      if (what == 'nloen' .or. what == 'NLOEN') then

         idgl      = nsec2(3)
         if (nvec == 1) then
            do j=1,idgl
               nsec2(22 + j) = kvec(1)
            enddo
         else
            do j=1,idgl
               nsec2(22 + j) = kvec(j)
            enddo
         endif
         
      else if (what == 'regular' .or. what == 'REGULAR') then
         
         if (kvec(1) /= 0) then
            nsec2(17) = 0
         else
            nsec2(17) = 1
            nsec2(6)  = 0
            idgl      = nsec2(3)
            nsec4(1)  = sum(nsec2(22 + 1:22 + idgl))
         endif

      endif

      END SUBROUTINE grib_set
