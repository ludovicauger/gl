SUBROUTINE melting

#include "tsmbkind.h"

USE YOMSSA   , ONLY : L_USE_MELTING,L_USE_MELTING
USE YOMARRAYS, ONLY : LSMASK   ,T2M      ,RMELTING
USE YOMFIELDS, ONLY : NLEN_ONE_SUPERFIELD,NLEN_ONE_SUPERFIELD
USE COMPHY   , ONLY : R_RKELVN ,R_RKELVN
use yomiod, only : nout


IMPLICIT NONE



! === END OF INTERFACE BLOCK ===
INTEGER_M :: j

if (L_use_melting) then
  do j=1,nlen_one_superfield
    if (T2M(j) > r_RKELVN .and. LSMASK(j)) then
      RMELTING(j) = 0.025_JPRB * (T2M(j) - r_RKELVN) ** 3
    else
      RMELTING(j) = 0
    endif
  enddo
else
  RMELTING(:) = 0
  write(NOUT,*)'*** Warning: MELTING is (artificially) ignored'
endif

END SUBROUTINE melting
