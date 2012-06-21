SUBROUTINE LADIFF(KSTART,KPROF,KPROMA,KFLEV,PALFA,POUTM,POUT)

#ifdef DOC
!**** *LADIFF- combination of two interpolations according
!              function kappa. It acts similarly as horizontal
!              diffusion.
!
!     Purpose.
!     --------
!  
!      Combination of two interpolated amounts with
!      different level of damping according function kappa.
!      It is equivalent to a non-linear gridpoint diffusion.
   
!**   Interface.
!     ----------
!        *CALL* *LADIFF(...)
   
!        Explicit arguments :
!        --------------------
!
!     INPUT:
!       KSTART  - first element of arrays where computations are performed.
!       KPROF   - depth of work.
!       KPROMA  - horizontal dimension.
!       KFLEV   - vertical dimension.
!       PALFA   - function controlling mergence.
!       POUTM   - interpolated amount by more diffusive interpolation.

!     INPUT/OUTPUT:
!       POUT    - interpolated amount by less diffusive interpolation
!                 corrected by diffusion.
      
!
!        Implicit arguments :
!        --------------------
 
!     Method.
!     -------
!        See documentation
  
!     Externals.
!     ----------
!        None

!     Reference.
!     ----------
   
!     Author.
!     -------
!        F. Vana  00-01-14
    
!     Modifications.
!     --------------
!     ------------------------------------------------------------------
#endif
 
#include "tsmbkind.h"
  
IMPLICIT NONE

! * INPUT:
INTEGER_M,INTENT(IN) :: KSTART
INTEGER_M,INTENT(IN) :: KPROF
INTEGER_M,INTENT(IN) :: KPROMA
INTEGER_M,INTENT(IN) :: KFLEV
REAL_B,INTENT(IN) :: PALFA(KPROMA,KFLEV)
REAL_B,INTENT(IN) :: POUTM(KPROMA,KFLEV)

! * INPUT/OUTPUT:
REAL_B,INTENT(INOUT) :: POUT(KPROMA,KFLEV)

!     ------------------------------------------------------------------

! * LOCAL INTEGER SCALARS:
INTEGER_M :: JLEV, JROF

!     ------------------------------------------------------------------

DO JLEV=1,KFLEV
  DO JROF=KSTART,KPROF
    POUT(JROF,JLEV)=POUT(JROF,JLEV)&
     &+PALFA(JROF,JLEV)*(POUTM(JROF,JLEV)-POUT(JROF,JLEV))
  ENDDO
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE LADIFF
