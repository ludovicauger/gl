SUBROUTINE MODRL(KCURRPO,KCURLPO,PFAC)

!**** *VMODRL* - MODIFY REJECTION LIMIT FOR QUALITY CONTROL

!          HEIKKI JARVINEN      ECMWF       15/SEP/1995
!          DRASKO VASILJEVIC    ECMWF       21/10/1999

!*    PURPOSE
!     -------

!        MODIFY DATUM REJECTION LIMIT FOR QUALITY CONTROL

!*    INTERFACE
!     ---------

!*       CALL MODRL(KCURRPO,KCURLPO,PFAC)
!     WHERE KCURRPO = CURRENT REPORT POINTER
!           KCURLPO = CURRENT LEVEL POINTER
!           PFAC    = MODIFICATION FACTOR

!       MODRL IS CALLED FROM

!*    METHOD
!     ------

!*    EXTERNALS
!     ---------

!*    MODIFICATIONS
!     -------------
!        H. Jarvinen 12 Dec 1996 : A modified subroutine call
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDB

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KCURRPO 
INTEGER(KIND=JPIM),INTENT(IN)    :: KCURLPO 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PFAC 

REAL(KIND=JPRB) :: ZHOOK_HANDLE
#include "abor1.intfb.h"

!*    ------------------------------------------------------------------

!*       1.       INITIALIZE
!                 ----------

!*          1.0   INITIALIZE AND SETUP FACTORS

IF (LHOOK) CALL DR_HOOK('MODRL',0,ZHOOK_HANDLE)
call abor1('MODRL should not be called')

IF (LHOOK) CALL DR_HOOK('MODRL',1,ZHOOK_HANDLE)
END SUBROUTINE MODRL

