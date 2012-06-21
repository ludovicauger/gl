SUBROUTINE VERINT(KPROMA,KSTART,KPROF,KFLEV,PIN,POUT,KTYPE)

!**** *VERINT*   Vertical integral

!     Purpose.
!     --------
!          This subroutine computes the vertical integral (with respect
!          to eta) of a function given at full model
!          levels using a general scheme
!          The integral is given either from the top (KTYPE=0) down
!          (or from the bottom (KTYPE=1) up) to each full model level

!**   Interface.
!     ----------
!        *CALL* *VERINT(..)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KPROMA  - horizontal dimension.
!          KSTART  - first element of work.
!          KPROF   - depth of work.
!          KFLEV   - number of model layers.
!          PIN     - Input field
!          KTYPE   - starting point of the integral (0=top, 1=bottom)

!        OUTPUT:
!                    eta
!                     _
!                    |
!          POUT :    | PIN deta   at each half model level
!                   _|
!                 KTYPE


!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!           none
!           Called by

!     Reference.

!     Author.
!     -------
!         M. Hortal (ECMWF)

!     Modifications.
!     --------------
!        Original : MAY 2000
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCVER  , ONLY : LVERTFE  ,NVSCH  ,RINTE

!     INPUT:

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFLEV
INTEGER_M :: KPROF
INTEGER_M :: KPROMA
INTEGER_M :: KSTART
INTEGER_M :: KTYPE

REAL_B :: PIN(KPROMA,KFLEV)
!     OUTPUT:
REAL_B :: POUT(KPROMA,KFLEV+1)

!     LOCAL:
REAL_B :: ZOUT(KPROMA,KFLEV+1)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JLE, JLEV, JROF


!     ------------------------------------------------------------------

IF(.NOT.LVERTFE) CALL ABOR1(' !!! LVERTFE=.F. !!!')
IF(KTYPE /= 0.AND.KTYPE /= 1) THEN
  WRITE(0,*) ' INVALID KTYPE IN VERINT =',KTYPE
  CALL ABOR1
ENDIF
DO JLEV=1,KFLEV+1
  DO JROF=KSTART,KPROF
    ZOUT(JROF,JLEV)=_ZERO_
  ENDDO
ENDDO

DO JLE=1,KFLEV
  DO JLEV=1,KFLEV+1
    DO JROF=KSTART,KPROF
      ZOUT(JROF,JLEV)=ZOUT(JROF,JLEV)+RINTE(JLEV,JLE)*PIN(JROF,JLE)
    ENDDO
  ENDDO
ENDDO

IF(KTYPE == 1) THEN
  DO JLEV=1,KFLEV+1
    DO JROF=KSTART,KPROF
      ZOUT(JROF,JLEV)=ZOUT(JROF,JLEV)-ZOUT(JROF,KFLEV+1)
    ENDDO
  ENDDO
ENDIF
DO JLEV=1,KFLEV+1
  DO JROF=KSTART,KPROF
    POUT(JROF,JLEV)=ZOUT(JROF,JLEV)
  ENDDO
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE VERINT
