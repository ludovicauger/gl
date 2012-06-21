SUBROUTINE SUGWD(KULOUT,KLEV,PVAH,PVBH)

!**** *SUGWD* INITIALIZE COMMON YOEGWD CONTROLLING GRAVITY WAVE DRAG

!     PURPOSE.
!     --------
!           INITIALIZE YOEGWD, THE COMMON THAT CONTROLS THE
!           GRAVITY WAVE DRAG PARAMETRIZATION.

!**   INTERFACE.
!     ----------
!        CALL *SUGWD* FROM *SUPHEC*
!              -----        ------

!        EXPLICIT ARGUMENTS :
!        --------------------
!        KULOUT      : LOGICAL UNIT FOR THE OUTPUT
!        PVAH,PVBH   : VERTICAL COORDINATE TABLE
!        KLEV        : NUMBER OF MODEL LEVELS

!        IMPLICIT ARGUMENTS :
!        --------------------
!        COMMON YOEGWD

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!        NONE

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        MARTIN MILLER             *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 90-01-01       ALSO : 95-01-20
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOEPHY   , ONLY : LEPHYS
USE YOEGWD   , ONLY : NKTOPG   ,GFRCRIT  ,GRCRIT   ,GVCRIT   ,&
            &GKDRAG   ,GKWAKE   ,GHMAX    ,GRAHILO  ,GSIGCR   ,&
            &GSSEC    ,GTSEC    ,GVSEC    ,NGWDLIM  ,GTENLIM


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KLEV
INTEGER_M :: KULOUT



!      ----------------------------------------------------------------

REAL_B :: PVAH(KLEV+1),PVBH(KLEV+1)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JK

!     LOCAL REAL SCALARS
REAL_B :: ZPM1R, ZPR, ZSIGT, ZPLIM


!*       1.    SET THE VALUES OF THE PARAMETERS
!              --------------------------------


GHMAX=10000._JPRB

ZSIGT=0.94_JPRB
ZPR  =80000._JPRB

!  As a security measure when running with few levels,
!  we force NKTOPG=KLEV to make sure it is defined

NKTOPG=KLEV

DO JK=KLEV,1,-1
  ZPM1R=_HALF_*(PVAH(JK)+PVAH(JK+1)+ZPR*(PVBH(JK)+PVBH(JK+1)))
  IF((ZPM1R/ZPR) >= ZSIGT)THEN
    NKTOPG=JK
  ENDIF
ENDDO

GSIGCR=0.80_JPRB

GKDRAG =0.3_JPRB
GKWAKE =1._JPRB

GRCRIT =0.25_JPRB
GFRCRIT=0.5_JPRB

GRAHILO=1._JPRB
GVCRIT =0._JPRB


!      ----------------------------------------------------------------

!*       2.    SET VALUES OF SECURITY PARAMETERS
!              ---------------------------------


GVSEC=0.10_JPRB
GSSEC=1.E-12_JPRB

GTSEC=1.E-07_JPRB

!      ----------------------------------------------------------------

!*       3.    SET VALUES OF PARAMETERS FOR LIMITING
!*             THE WIND TENDENCIES IN STRATOSPHERE AND MESOSPHERE

! WIND TENDENCIES LIMITED ABOVE 50hPa
IF(KLEV > 19)THEN
  ZPLIM=5000._JPRB
ELSE
  ZPLIM=3000._JPRB
ENDIF

NGWDLIM=0
DO JK=1,KLEV
  IF(_HALF_*(PVAH(JK)+PVAH(JK+1)) >= ZPLIM) THEN
    NGWDLIM=JK
    EXIT
  ENDIF
ENDDO

! * Reset NGWDLIM in order to have NGWDLIM+1 < 1 if ECMWF physics is not called,
!   because the following test on PVBH(NGWDLIM+1) must NEVER generate an
!   abor1 when ECMWF physics is not called.
IF (.NOT.LEPHYS) NGWDLIM=-1

WRITE(KULOUT,*) ' SUGWD: NGWDLIM=',NGWDLIM

! SECURITY CHECK
IF(PVBH(NGWDLIM+1) > 1.E-12_JPRB ) THEN
  CALL ABOR1(' SUGWD: level NGWDLIM not a pure pressure level. &
      & Decrease ZPLIM in SUGWD!')
ENDIF

! WIND TENDENCIES LIMITED TO LESS OR EQUAL TO 20.m/s per hour
GTENLIM=20.0_JPRB/3600.0_JPRB
WRITE(KULOUT,*) ' SUGWD: GTENLIM=',GTENLIM

RETURN
END SUBROUTINE SUGWD
