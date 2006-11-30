SUBROUTINE THIPERR(PLEV1,PLEV2,KOBTYP,KCDTYP,PLAT,PLON,POBTIM,PWEIGHT,PERERR)

!**** SUBROUTINE OBSPERR - THICKNESS PERSISTENCE ERROR (TERM 2
!                          AND FINAL)

!        D. VASILJEVIC    ECMWF    17/10/1994

!     PURPOSE
!     -------

!        FINAL THICKNESS PERSISTENCE ERROR

!**   INTERFACE
!     ---------

!        CALL THIPERR(PLEV1,PLEV2,
!                     KOBTYP,KCDTYP,PLAT,PLON,POBTIM,
!                     PWEIGHT,PERERR)

!     WHERE:
!            PLEV1  = PRESSURE LEVEL 1 (VERTICAL REF. 1)
!            PLEV2  = PRESSURE LEVEL 2 (VERTICAL REF. 2)
!            KOBTYP = OBS. TYPE
!            KCDTYP = CODE TYPE  
!            PLAT   = LAT.
!            PLON   = LON.
!            POBTIM = TIME DIFFERENCE
!            PWEIGHT= WEIGHT
!            PERERR = FINAL PER. ERR.

!        THIPERR IS CALLED BY SUBROUTINE THICPWC

!     METHOD
!     ------

!**   HISTORY
!     -------

!-----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMANCS  , ONLY : RMDI

IMPLICIT NONE

REAL(KIND=JPRB)                  :: PLEV1 ! Argument NOT used
REAL(KIND=JPRB)                  :: PLEV2 ! Argument NOT used
INTEGER(KIND=JPIM)               :: KOBTYP ! Argument NOT used
INTEGER(KIND=JPIM)               :: KCDTYP ! Argument NOT used
REAL(KIND=JPRB)                  :: PLAT ! Argument NOT used
REAL(KIND=JPRB)                  :: PLON ! Argument NOT used
REAL(KIND=JPRB)                  :: POBTIM ! Argument NOT used
REAL(KIND=JPRB)                  :: PWEIGHT ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PERERR 
REAL(KIND=JPRB) :: ZPERER2
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!*

!        1.       THICKNESS PERSISTENCE ERROR (TERM 2)
!                 ------------------------------------

IF (LHOOK) CALL DR_HOOK('THIPERR',0,ZHOOK_HANDLE)
ZPERER2 = RMDI

!-----------------------------------------------------------------------

!*       2.       DEFINE WEIGHT (IT IS AN INPUT ARGUMENT NOW)
!                 ------------------------------------------

!*
!-----------------------------------------------------------------------

!        3.       FIND OUT LAYER
!                 --------------

!*
!-----------------------------------------------------------------------

!        4.       FINAL PERSISTENCE ERROR
!                 -----------------------

PERERR  =  RMDI
!*
!-----------------------------------------------------------------------

!        5.       RETURN
!                 ------

IF (LHOOK) CALL DR_HOOK('THIPERR',1,ZHOOK_HANDLE)
END SUBROUTINE THIPERR
