SUBROUTINE PWCOERR(KOBTYP,KSQOBTYP,KCDTYP,KSQCDTYP,PLAT,PLON,&
 & PRES1,PRES2,CDERROR,&
 & POBSERR                                   )  

!****  SUBROUTINE PWCOERR - PWC OBSERVATION ERROR

!         D. VASILJEVIC     ECMWF    21/10/94

!      PURPOSE
!      -------

!        RETRIEVE PWC OBSERVATION ERROR

!**   INTERFACE
!     ---------

!        CALL PWCOERR(KOBTYP,KSQOBTYP,KCDTYP,KSQCDTYP,PLAT,PLON,
!                     PRES1,PRES2,CDERROR,
!                     POBSERR                                   )
!     WHERE:
!           KOBTYP   = OBS. TYPE
!           KSQOBTYP = OBS. TYPE SQ. NO.
!           KCDTYP   = CODE TYPE
!           KSQCDTYP = CODE TYPE SQ. NO.
!           PLAT     = LATITUDE
!           PLON     = LONGITUDE
!           PRES1    = PRESSURE (VERTICAL REF. 1)
!           PRES2    = PRESSURE (VERTICAL REF. 2)
!           CDERROR  = ERROR TYPE
!           POBSERR  = OBS. ERROR

!         PWCOERR IS CALLED BY SUBROUTINE THICPWC

!     METHOD
!     ------

!        THE OBSERVATION ERROR IS ASSIGNED DEPENDING ON THE OBSERVATION
!     TYPE, ITS VERTICAL POSITION.

!     EXTERNALS
!     ---------

!        ENDRUN - ABORT

!**   MODIFICATIONS
!     -------------

!-----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMANCS  , ONLY : RMDI
USE YOMOERR  , ONLY : RROUND

IMPLICIT NONE

INTEGER(KIND=JPIM)               :: KOBTYP ! Argument NOT used
INTEGER(KIND=JPIM)               :: KSQOBTYP ! Argument NOT used
INTEGER(KIND=JPIM)               :: KCDTYP ! Argument NOT used
INTEGER(KIND=JPIM)               :: KSQCDTYP ! Argument NOT used
REAL(KIND=JPRB)                  :: PLAT ! Argument NOT used
REAL(KIND=JPRB)                  :: PLON ! Argument NOT used
REAL(KIND=JPRB)                  :: PRES1 ! Argument NOT used
REAL(KIND=JPRB)                  :: PRES2 ! Argument NOT used
CHARACTER(LEN=*)                 :: CDERROR ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(OUT)   :: POBSERR 
INTEGER(KIND=JPIM) :: IAREA
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!*
!-----------------------------------------------------------------------

!        0.       PRESET
!                 ------

!*          0.1   MISSING IND. FOR OBS. ERROR

IF (LHOOK) CALL DR_HOOK('PWCOERR',0,ZHOOK_HANDLE)
POBSERR= RMDI

!*          0.2   GEOGRAPHICAL AREA TO AREA 1

IAREA  =   1
!*
!-----------------------------------------------------------------------

!        1.       PWC ERRORS
!                 ----------

!*          1.1   FIND OUT LAYER

!*          1.2   ASSIGN ERROR

POBSERR = RROUND
!*
!-----------------------------------------------------------------------

!        2.       RETURN
!                 ------

IF (LHOOK) CALL DR_HOOK('PWCOERR',1,ZHOOK_HANDLE)
END SUBROUTINE PWCOERR
