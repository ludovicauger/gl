SUBROUTINE LATBAND(POBSLAT,KLEN,&
    &PLATSOUTH,  PLATNORTH,&
    &KSOUTH, KNORTH)

#include "tsmbkind.h"

IMPLICIT NONE

REAL_B, intent(in)     :: POBSLAT(:,:)
INTEGER_M, intent(in)  :: KLEN
REAL_B, intent(in)     :: PLATSOUTH,  PLATNORTH
INTEGER_M, intent(out) :: KSOUTH, KNORTH
END SUBROUTINE latband
