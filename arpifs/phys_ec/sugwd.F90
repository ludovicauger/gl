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

USE YOEGWD   , ONLY : NKTOPG   ,GFRCRIT  ,GRCRIT   ,GVCRIT   ,&
            &GKDRAG   ,GKWAKE   ,GHMAX    ,GRAHILO  ,GSIGCR   ,&
            &GSSEC    ,GTSEC    ,GVSEC


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KLEV
INTEGER_M :: KULOUT



!      ----------------------------------------------------------------

REAL_B :: PVAH(KLEV+1),PVBH(KLEV+1)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JK

!     LOCAL REAL SCALARS
REAL_B :: ZPM1R, ZPR, ZSIGT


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

RETURN
END SUBROUTINE SUGWD
