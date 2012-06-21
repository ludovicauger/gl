SUBROUTINE CHKOBTIM(LDSLOT,KACTIM)

!**** *CHKOBTIM* - Controls if an observation time slot is available.
!                  (3D/4D VAR)

!     Purpose.
!     --------
!     Controls time slot.

!**   Interface.
!     ----------
!        *CALL* *CNT4AD

!        Explicit arguments :
!        --------------------
!        LDSLOT : .T. IF A TIME SLOT IS TO BE USED

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Jean-Noel Thepaut *ECMWF*

!     Modifications.
!     --------------
!        Original : 92-07-20
!        Modified : 98-01-21 F.Veerse Remove RSTATI which is exclusively
!                                     dedicated to the radiation scheme
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIMO  , ONLY : NOBTOTG
USE YOMCT0   , ONLY : LOBS
USE YOMCT3   , ONLY : NSTEP
USE YOMECTAB , ONLY : NTSLOTNO
USE YOMLUN   , ONLY : NULOUT
USE YOMDYN   , ONLY : TSTEP


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KACTIM

!     DUMMY LOGICAL SCALARS
LOGICAL LDSLOT



!     LOCAL INTEGER SCALARS
INTEGER_M :: IHOUR, JHSLOT

!     LOCAL REAL SCALARS
REAL_B :: ZHOUR, ZINTMAX, ZINTMIN, ZSTATI, ZTISL


!      -----------------------------------------------------------

!*       1.    Check observation time.
!              -----------------------

ZSTATI=REAL(NINT(NSTEP*TSTEP),JPRB)
ZHOUR = ZSTATI/3600._JPRB
IHOUR = NINT(ZHOUR)
DO JHSLOT=0,IHOUR
  ZTISL=REAL(JHSLOT,JPRB)*3600._JPRB
  ZINTMIN=ZTISL-TSTEP/_TWO_
  ZINTMAX=ZTISL+TSTEP/_TWO_

  IF(ZSTATI > ZINTMIN.AND.ZSTATI <= ZINTMAX) THEN
    NTSLOTNO=KACTIM
    KACTIM=KACTIM+1
    WRITE(UNIT=NULOUT,FMT='('' TIME SLOT NO : '',I3 &
     &,'' NSTEP : '',I3 &
     &,'' MODEL TIME (SINCE START) : '',F6.0)')&
     &NTSLOTNO,NSTEP,ZSTATI
    IF(LOBS)      THEN
      CALL OBSPREP('V')
    ENDIF
    IF(NOBTOTG > 0) THEN
      LDSLOT=.TRUE.
      GO TO 200
    ENDIF
  ENDIF
ENDDO
!     ------------------------------------------------------------------

!*    End of the loop.

200 CONTINUE

RETURN
END SUBROUTINE CHKOBTIM


