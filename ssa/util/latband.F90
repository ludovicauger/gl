SUBROUTINE LATBAND(POBSLAT,KLEN,PLATSOUTH,  PLATNORTH,KSOUTH, KNORTH)

#include "tsmbkind.h"

IMPLICIT NONE

REAL_B, intent(in)     :: POBSLAT(:,:)
INTEGER_M, intent(in)  :: KLEN
REAL_B, intent(in)     :: PLATSOUTH,  PLATNORTH
INTEGER_M, intent(out) :: KSOUTH, KNORTH

! === END OF INTERFACE BLOCK ===
INTEGER_M :: j
REAL_B :: zlatsouth, zlatnorth

zlatsouth = max(-90._JPRB, PLATSOUTH)
zlatnorth = min(90._JPRB, PLATNORTH)

KSOUTH = 1
do j=1,KLEN
  if (POBSLAT(1,j) >= zlatsouth) then
    KSOUTH = j
    exit
  endif
enddo

KNORTH = KLEN
do j=KLEN,1,-1
  if (POBSLAT(1,j) <= zlatnorth) then
    KNORTH = j
    exit
  endif
enddo

END SUBROUTINE LATBAND



