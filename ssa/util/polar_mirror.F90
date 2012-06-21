SUBROUTINE polar_mirror(pexp_field)

#include "tsmbkind.h"

USE COMRES   , ONLY : NDGL     ,NLOEN    ,NLAT_PTR


IMPLICIT NONE

REAL_B, intent(inout) :: pexp_field(:)


! === END OF INTERFACE BLOCK ===
INTEGER_M :: jlat, jlon, idlon
INTEGER_M :: j, j_from, j_to
INTEGER_M :: jjlat(2)

jjlat(1) = 0
jjlat(2) = NDGL+1

do j=1,2
  jlat = jjlat(j)
  idlon  = NLOEN(jlat)
  j_to   = NLAT_PTR(jlat)

!--   North pole
  if (jlat ==      0) j_from = NLAT_PTR(jlat+2)
!--   South pole
  if (jlat == NDGL+1) j_from = NLAT_PTR(jlat-2)

  do jlon=1,idlon/2
    pexp_field(j_to+jlon) = pexp_field(j_from+jlon+idlon/2)
  enddo

  do jlon=idlon/2+1,idlon
    pexp_field(j_to+jlon) = pexp_field(j_from+jlon-idlon/2)
  enddo
enddo

END SUBROUTINE polar_mirror
