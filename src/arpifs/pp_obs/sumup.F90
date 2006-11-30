SUBROUTINE SUMUP(KOBS,KSTART,KEND,KVNO,KTLEN,PTOPP,PBOTP)

!**** SUBROUTINE SUMUP - SUM UP REPORTED THICKNESS/PWC LAYERS

!        D. VASILJEVIC    ECMWF    17/10/1984
!        S. SAARINEN      ECMWF    23/06/1999 for ODB

!     PURPOSE
!     -------

!        SUM UP REPORTED THICKNESS/PWC LAYERS

!**   INTERFACE
!     ---------

!        CALL SUMUP(KOBS,KSTART,KEND
!                  ,KVNO,KTLEN,PTOPP,PBOTP)
!     WHERE: 
!            KOBS   = CURRENT OBS
!            KSTART = CMA START POSITION
!            KEND   = CMA END POSITION
!            KVNO   = VARIABLE NUMBER
!            KTLEN  = LEN. OF LAYER TABLE
!            PTOPP  = TOP PRESSURE LAYER TABLE
!            PBOTP  = BOTTOM PRESSURE LAYER TABLE

!        SUMUP IS CALLED BY SUBROUTINE THICKPWC

!     METHOD
!     ------

!        LOOP OVER SATEM REPORT AND TRY TO SUM UP REPORTED THICKNESS
!    OR PWC LAYERS SO TO MAKE ANALYSIS LAYER.

!     EXTERNALS
!     ---------

!        CMOCTMAP - MAP CMA OBS./CODE TYPES TO SQ. NO.
!        CHDEVE2  - SET AN EVENT TO EVENT WORD 2

!**   MODIFICATIONS
!     -------------
!        Erik Andersson  951205 - Porting this code from COH to IFS
!        Heikki Jarvinen 960303 - Setting the events properly

!-----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDB

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KTLEN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KOBS 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KEND 
INTEGER(KIND=JPIM),INTENT(IN)    :: KVNO 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTOPP(KTLEN) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PBOTP(KTLEN) 

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

!-----------------------------------------------------------------------

!*       1.       SUM UP REPORTED THICKNESS/PWC LAYERS
!                 ------------------------------------

!*          1.0   PRESET

IF (LHOOK) CALL DR_HOOK('SUMUP',0,ZHOOK_HANDLE)
call abor1('SUMUP should not be called')

IF (LHOOK) CALL DR_HOOK('SUMUP',1,ZHOOK_HANDLE)
END SUBROUTINE SUMUP
