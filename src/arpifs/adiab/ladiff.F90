SUBROUTINE LADIFF(KSTART,KPROF,KPROMA,KFLEV,PALFA,POUTM,POUT)

#ifdef DOC
!**** *LADIFF- combination of two interpolations according
!              function kappa. It acts similarly as horizontal
!              diffusion.

!     Purpose.
!     --------

!      Combination of two interpolated amounts with
!      different level of damping according function kappa.
!      It is equivalent to a non-linear gridpoint diffusion.
   
!**   Interface.
!     ----------
!        *CALL* *LADIFF(...)
   
!        Explicit arguments :
!        --------------------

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
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------
#endif
 
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
  
IMPLICIT NONE

! * INPUT:
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PALFA(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POUTM(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: POUT(KPROMA,KFLEV) 
! * INPUT/OUTPUT:
!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JLEV, JROF
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LADIFF',0,ZHOOK_HANDLE)
DO JLEV=1,KFLEV
  DO JROF=KSTART,KPROF
    POUT(JROF,JLEV)=POUT(JROF,JLEV)&
     & +PALFA(JROF,JLEV)*(POUTM(JROF,JLEV)-POUT(JROF,JLEV))  
  ENDDO
ENDDO

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LADIFF',1,ZHOOK_HANDLE)
END SUBROUTINE LADIFF
