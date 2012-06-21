SUBROUTINE shuffle_rest(kpoolno, kandat, kantim, &
 & kddr, pddr, LDtransform, knumtsl, knmxupd) 

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE yomct0b, only : LECMWF
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

IMPLICIT NONE
INTERFACE
#include "makedesc.h"
END INTERFACE

INTEGER(KIND=JPIM), intent(in) :: kpoolno, kandat, kantim, kddr, knumtsl, knmxupd
REAL(KIND=JPRB)   , intent(in) :: pddr(kddr)
logical  , intent(in) :: LDtransform
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-- Update (lat,lon) & statid : degrees -> radians & right shift of statid
!   Make ident@hdr

IF (LHOOK) CALL DR_HOOK('SHUFFLE_REST',0,ZHOOK_HANDLE)
if (LDtransform) CALL dotransf(.TRUE., kpoolno)

!-- TIMESLOT_INDEX
CALL maketimeslot_index(KPOOLNO, KNUMTSL)

!-- DDRs --
CALL makeddrs(KPOOLNO, KDDR, PDDR)

!-- DESC --
if (LDtransform.or.(.not.LECMWF)) then
  CALL makedesc(KPOOLNO, KANDAT, KANTIM, KNMXUPD, KLATLON_RAD=1)
else
  CALL makedesc(KPOOLNO, KANDAT, KANTIM, KNMXUPD)
endif
IF (LHOOK) CALL DR_HOOK('SHUFFLE_REST',1,ZHOOK_HANDLE)

END SUBROUTINE shuffle_rest
