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
!        D.SALMOND : APRIL 2002 FORTRAN Matrix multiply replace by BLAS routine
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCVER  , ONLY : LVERTFE  ,NVSCH  ,RINTE
USE YOMLUN   , ONLY : NULERR

!     ------------------------------------------------------------------

IMPLICIT NONE

! * INPUT:
INTEGER_M,INTENT(IN) :: KPROMA
INTEGER_M,INTENT(IN) :: KSTART
INTEGER_M,INTENT(IN) :: KPROF
INTEGER_M,INTENT(IN) :: KFLEV
REAL_B,INTENT(IN)    :: PIN(KPROMA,KFLEV)
INTEGER_M,INTENT(IN) :: KTYPE
! * OUTPUT:
REAL_B,INTENT(OUT)   :: POUT(KPROMA,KFLEV+1)

!     ------------------------------------------------------------------

! * LOCAL REAL ARRAYS:
REAL_B :: ZOUT(KPROMA,KFLEV+1)

! * LOCAL INTEGER SCALARS:
INTEGER_M :: JLE, JLEV, JROF, IDB

!     ------------------------------------------------------------------

IF(.NOT.LVERTFE) CALL ABOR1(' !!! LVERTFE=.F. IN VERINT !!!')
IF(KTYPE /= 0.AND.KTYPE /= 1) THEN
  WRITE(NULERR,*) ' INVALID KTYPE IN VERINT =',KTYPE
  CALL ABOR1(' VERINT: ABOR1 CALLED')
ENDIF

! MATRIX MULTIPLY REPLACED BY BLAS ROUTINE

!DO JLEV=1,KFLEV+1
!  DO JROF=KSTART,KPROF
!    ZOUT(JROF,JLEV)=_ZERO_
!  ENDDO
!ENDDO
!DO JLE=1,KFLEV
!  DO JLEV=1,KFLEV+1
!    DO JROF=KSTART,KPROF
!      ZOUT(JROF,JLEV)=ZOUT(JROF,JLEV)+RINTE(JLEV,JLE)*PIN(JROF,JLE)
!    ENDDO
!  ENDDO
!ENDDO

IDB=SIZE(RINTE,DIM=1)
CALL DGEMM('N','T',KPROF-KSTART+1,KFLEV+1,KFLEV, &
      &   _ONE_,PIN,KPROMA,RINTE,IDB,_ZERO_,ZOUT,KPROMA)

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
