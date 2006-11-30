SUBROUTINE THIOERR(KOBTYP,KSQOBTYP,KCDTYP,KSQCDTYP,PLAT,PLON,&
 & PRES1,PRES2,CDERROR,&
 & POBSERR                                   )  

!****  SUBROUTINE THIOERR - THICKNESS OBSERVATION ERROR

!         D. VASILJEVIC     ECMWF    21/10/94

!      PURPOSE
!      -------

!        RETRIEVE THICKNESS OBSERVATION ERROR

!**   INTERFACE
!     ---------

!        CALL THIOERR(KOBTYP,KSQOBTYP,KCDTYP,KSQCDTYP,PLAT,PLON,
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

!         THIOERR IS CALLED BY SUBROUTINE THICPWC

!     METHOD
!     ------

!        THE OBSERVATION ERROR IS ASSIGNED DEPENDING ON THE OBSERVATION
!     TYPE, ITS VERTICAL POSITION.

!     EXTERNALS
!     ---------

!        ENDRUN - ABORT

!**   MODIFICATIONS
!     -------------
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Hamrud      01-DEc-2003 CY28R1 Cleaning

!-----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMANCS  , ONLY : RMDI
USE YOMOERR  , ONLY : OECLETH  ,OECLOTH  ,OEMICTH
USE YOMLVLY  , ONLY : NOTHLAY  ,TTHLAY   ,BTHLAY
USE YOMLUN   , ONLY : NULOUT

IMPLICIT NONE

INTEGER(KIND=JPIM)               :: KOBTYP ! Argument NOT used
INTEGER(KIND=JPIM),INTENT(IN)    :: KSQOBTYP 
INTEGER(KIND=JPIM)               :: KCDTYP ! Argument NOT used
INTEGER(KIND=JPIM),INTENT(IN)    :: KSQCDTYP 
REAL(KIND=JPRB)                  :: PLAT ! Argument NOT used
REAL(KIND=JPRB)                  :: PLON ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRES1 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRES2 
CHARACTER(LEN=*)  ,INTENT(IN)    :: CDERROR 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: POBSERR 
INTEGER(KIND=JPIM) :: IAREA, ILY, JLY
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

!*
!-----------------------------------------------------------------------

!        0.       PRESET
!                 ------

!*          0.1   MISSING IND. FOR OBS. ERROR

IF (LHOOK) CALL DR_HOOK('THIOERR',0,ZHOOK_HANDLE)
POBSERR= RMDI

!*          0.2   GEOGRAPHICAL AREA TO AREA 1

IAREA  =   1
!*
!-----------------------------------------------------------------------

!        1.       THICKNESS ERRORS
!                 ----------------

!*          1.1   FIND OUT LAYER

ILY = -1
DO JLY = 1 , NOTHLAY
  IF(PRES1 == TTHLAY(JLY).AND.PRES2 == BTHLAY(JLY)     )      THEN
    ILY = JLY
    EXIT
  ENDIF
ENDDO

!*          1.1.1 LAYER NOT FOUND

IF(ILY == -1) THEN
  WRITE(NULOUT,'(''0ERROR IN SUBROUTINE THIOERR; WANTED LAYER NOT'','' FOUND'')')
  CALL ABOR1('SUBROUTINE THIOERR')
ENDIF

!*          1.2   ASSIGN ERROR


!*          1.2.1 CLEAR ERROR

IF(CDERROR == 'CLEAR')       THEN
  POBSERR = OECLETH(ILY,IAREA,KSQCDTYP,KSQOBTYP)

!*          1.2.2 CLOUDY ERROR

ELSEIF(CDERROR == 'CLOUDY') THEN
  POBSERR = OECLOTH(ILY,IAREA,KSQCDTYP,KSQOBTYP)

!*          1.2.3 MICROWAVE ERROR

ELSEIF(CDERROR == 'MICWAV') THEN
  POBSERR = OEMICTH(ILY,IAREA,KSQCDTYP,KSQOBTYP)

!*          1.2.4 NOT KNOWN TYPE

ELSE
  WRITE(NULOUT,'(''0ERROR IN SUBROUTINE THIOERR'')')
  WRITE(NULOUT,'('' ERROR TYPE NOT KNOWN: '',A)')   CDERROR
  CALL ABOR1('SUBROUTINE THIOERR')
ENDIF
!*
!-----------------------------------------------------------------------

!        2.       RETURN
!                 ------

IF (LHOOK) CALL DR_HOOK('THIOERR',1,ZHOOK_HANDLE)
END SUBROUTINE THIOERR
