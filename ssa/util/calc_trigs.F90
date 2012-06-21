SUBROUTINE calc_trigs(PVAR, PTRIGS, KLEN)

#include "tsmbkind.h"

USE PAROBS
USE COMPHY   , ONLY : RDIANS


IMPLICIT NONE
REAL_B, intent(in)  :: PVAR(:,:)
REAL_B, intent(out) :: PTRIGS(:,:)
INTEGER_M, intent(in) :: KLEN


! === END OF INTERFACE BLOCK ===
INTEGER_M :: j
REAL_B :: zlat, zlon

do j=1,KLEN
  zlat = PVAR(jpraw_lat,j) * RDIANS
  zlon = PVAR(jpraw_lon,j) * RDIANS
  PTRIGS(j,1) = cos(zlat)
  PTRIGS(j,2) = sin(zlat)
  PTRIGS(j,3) = cos(zlon)
  PTRIGS(j,4) = sin(zlon)
enddo

END SUBROUTINE calc_trigs
