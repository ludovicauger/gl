SUBROUTINE lon_wraps(pfield, koverlap)

#include "tsmbkind.h"

USE COMRES   , ONLY : NDGL     ,NLOEN    ,NLAT_PTR


IMPLICIT NONE

REAL_B, intent(inout) :: pfield(:)
INTEGER_M, intent(in) :: koverlap


! === END OF INTERFACE BLOCK ===
INTEGER_M :: j, jj

if (koverlap > 0) then

  do j=1,koverlap
    do jj=0,NDGL+1
      pfield(NLAT_PTR(jj) + NLOEN(jj) + j) =&
       &pfield(NLAT_PTR(jj)             + j)
    enddo
  enddo

endif

END SUBROUTINE lon_wraps
