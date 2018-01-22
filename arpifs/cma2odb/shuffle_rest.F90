SUBROUTINE shuffle_rest(kpoolno, kandat, kantim, &
 & kddr, pddr, LDtransform, knumtsl, ktsl, knmxupd) 

USE PARKIND1, ONLY : JPIM, JPRD
USE YOMCT0,   ONLY : LECMWF
USE YOMHOOK,  ONLY : LHOOK, DR_HOOK

IMPLICIT NONE

#include "makedesc.intfb.h"
#include "maketimeslot_index.intfb.h"

INTEGER(KIND=JPIM), intent(in) :: kpoolno, kandat, kantim, kddr, knumtsl, knmxupd
INTEGER(KIND=JPIM), INTENT(IN) :: ktsl(0:KNUMTSL,2)
REAL(KIND=JPRD)   , intent(in) :: pddr(kddr)
logical  , intent(in) :: LDtransform
REAL(KIND=JPRD) :: ZHOOK_HANDLE

!-- Update (lat,lon) & statid : degrees -> radians & right shift of statid
!   Make ident@hdr

IF (LHOOK) CALL DR_HOOK('SHUFFLE_REST',0,ZHOOK_HANDLE)
!*AFif (LDtransform) CALL dotransf(.TRUE., kpoolno)

!-- TIMESLOT_INDEX
CALL maketimeslot_index(KPOOLNO, KNUMTSL, ktsl )

!-- DESC --
CALL makedesc(KPOOLNO, KANDAT, KANTIM, KNMXUPD, KLATLON_RAD=1)
IF (LHOOK) CALL DR_HOOK('SHUFFLE_REST',1,ZHOOK_HANDLE)

END SUBROUTINE shuffle_rest
