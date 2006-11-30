SUBROUTINE THINUP(KOBS,KVNO)

!**** SUBROUTINE THINUP - BREAK UP REPORTED THICKNESS/PWC LAYERS

!        D. VASILJEVIC    ECMWF    17/10/1984
!        S. SAARINEN      ECMWF    23/06/1999 for ODB

!     PURPOSE
!     -------

!        BREAK UP REPORTED THICKNESS/PWC LAYERS

!**   INTERFACE
!     ---------

!        CALL THINUP(KOBS,KVNO)
!     WHERE:
!            KOBS   = CURRENT OBSERVATION
!            KVNO   = VARIABLE NUMBER

!        THINUP IS CALLED BY SUBROUTINE THICPWC

!     METHOD
!     ------

!        LOOP OVER SATEM REPORT AND TRY TO BREAK UP REPORTED THICKNESS
!    OR PWC LAYERS AS FAR AS POSSIBLE.

!     EXTERNALS
!     ---------

!        CMOCTMAP - MAP CMA OBS./CODE TYPES TO SQ. NO.
!        CHDEVE2  - SET AN EVENT TO EVENT WORD 2

!**   MODIFICATION
!     ------------
!        Erik Andersson  951205 - Porting this code from COH to IFS
!        Heikki Jarvinen 960303 - Setting the events properly

!-----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDB

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KOBS
INTEGER(KIND=JPIM),INTENT(IN)    :: KVNO

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

!*
!-----------------------------------------------------------------------

!        1.       BREAK UP REPORTED THICKNESS/PWC LAYERS
!                 --------------------------------------

!*          1.0   PRESET

IF (LHOOK) CALL DR_HOOK('THINUP',0,ZHOOK_HANDLE)
call abor1('THINUP should not be called')

IF (LHOOK) CALL DR_HOOK('THINUP',1,ZHOOK_HANDLE)
END SUBROUTINE THINUP
