subroutine rad2deg_latlon(io, &
                          a, nra_a, nrows_a, ncols_a, &
                          jp_lat, jp_lon)

#include "tsmbkind.h"

implicit none

INTEGER_M, intent(in) :: io, nra_a, nrows_a, ncols_a, jp_lat, jp_lon
REAL_B, intent(inout) :: a(nra_a, 0:ncols_a)

INTEGER_M j
REAL_B ZARG, rad2deg
rad2deg(ZARG) =  57.295779513082323d0 * ZARG

do j=1,nrows_a
  a(j, jp_lat) = rad2deg(a(j, jp_lat))
  a(j, jp_lon) = rad2deg(a(j, jp_lon))
enddo

end subroutine rad2deg_latlon

