SUBROUTINE VERINTAD(KPROMA,KSTART,KPROF,KFLEV,PIN,POUT,KTYPE)

!**** *VERINT*   Adjoint of Vertical Integral

!     Purpose.
!     --------
!          This subroutine computes the adjoint of the vertical integral 
!          (with respect to eta) of a function given at full model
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
!          POUT :    | PIN deta   at each full model level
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
!         A. Untch (ECMWF)

!     Modifications.
!     --------------
!        Original : Dec. 2000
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
INTEGER_M,INTENT(IN) :: KTYPE

! * Matches with INPUT data in the direct code.
REAL_B,INTENT(INOUT) :: PIN(KPROMA,KFLEV)

! * Matches with OUTPUT data in the direct code:
REAL_B,INTENT(INOUT) :: POUT(KPROMA,KFLEV+1)

!     ------------------------------------------------------------------

! * LOCAL INTEGER SCALARS:
INTEGER_M :: JLE, JLEV, JROF, IDB

!     ------------------------------------------------------------------

IF(.NOT.LVERTFE) CALL ABOR1(' !!! LVERTFE=.F. IN VERINTAD !!!')
IF(KTYPE /= 0.AND.KTYPE /= 1) THEN
  WRITE(NULERR,*) ' INVALID KTYPE IN VERINTAD =',KTYPE
  CALL ABOR1(' VERINTAD: ABOR1 CALLED')
ENDIF

IF(KTYPE == 1) THEN
  POUT(:,KFLEV+1)=_ZERO_
  DO JLEV=1,KFLEV
    DO JROF=KSTART,KPROF
      POUT(JROF,KFLEV+1)=POUT(JROF,KFLEV+1)-POUT(JROF,JLEV)
    ENDDO
  ENDDO
ENDIF

!MATRIX MULTIPLY REPLACED BY BLAS ROUTINE
 
!PIN(KSTART:KPROF,1:KFLEV)=_ZERO_
!DO JLEV=1,KFLEV
!  DO JLE=1,KFLEV+1
!    DO JROF=KSTART,KPROF
!      PIN(JROF,JLEV)=PIN(JROF,JLEV)+RINTE(JLE,JLEV)*POUT(JROF,JLE)
!    ENDDO
!  ENDDO
!ENDDO

IDB=SIZE(RINTE,DIM=1)
CALL DGEMM('N','N',KPROF-KSTART+1,KFLEV,KFLEV+1, &
&           _ONE_,POUT,KPROMA,RINTE,IDB,_ZERO_,PIN,KPROMA)

POUT(:,:)=_ZERO_

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE VERINTAD
