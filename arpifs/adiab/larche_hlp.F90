#ifdef DOC
!**** *LARCHE_HLP -  semi-LAgrangian scheme:
!                    interface with routines of library MASS;
!                    these routines being called for example in routine LARCHE.

!     Purpose.
!     --------
!      Routines JFH_VMOD,JFH_VIF2,VEXP_,VASIN_

!**   Interface.
!     ----------

!        Explicit arguments :
!        --------------------

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------

!     Author.
!     -------
!        ???

!     Modifications.
!     --------------
!        Original : SEPTEMBER 2003.
!        Modified : 22 Sep 2003 K. YESSAD: rewrite in DOCTOR norm.
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------
#endif

#ifdef RS6K
! @process OPT(3),STRICT
#endif
SUBROUTINE JFH_VMOD(PF,PC,KN)
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
!     USE XLF_FP_UTIL
!     ------------------------------------------------------------------
IMPLICIT NONE
! * DUMMY:
INTEGER(KIND=JPIM),INTENT(IN)    :: KN 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PF(KN) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PC 
INTEGER(KIND=JPIM) :: JI
REAL(KIND=JPRB) :: ZT,ZX
! * PARAMETER:
REAL(KIND=JPRB) :: PPRND
REAL(KIND=JPRB) :: ZHOOK_HANDLE
PARAMETER(PPRND=2.0_JPRB**52+2.0_JPRB**51)
!     ------------------------------------------------------------------
!     MODE=SET_ROUND_MODE(FP_RND_RN)
IF (LHOOK) CALL DR_HOOK('JFH_VMOD',0,ZHOOK_HANDLE)
DO JI=1,KN
  ZT=PF(JI)*(1.0_JPRB/PC)
  ZX=ZT-SIGN(0.5_JPRB,ZT)
  ZT=ZT-((PPRND+ZX)-PPRND)
  PF(JI)=PC*ZT
ENDDO
IF (LHOOK) CALL DR_HOOK('JFH_VMOD',1,ZHOOK_HANDLE)
!     MODE=SET_ROUND_MODE(MODE)
!     ------------------------------------------------------------------
END SUBROUTINE JFH_VMOD

#ifdef RS6K
@process OPT(3),NOSTRICT
#endif
SUBROUTINE JFH_VIF2(PA,KN)
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
!     ------------------------------------------------------------------
IMPLICIT NONE
! * DUMMY:
INTEGER(KIND=JPIM),INTENT(IN) :: KN
REAL(KIND=JPRB),INTENT(INOUT) :: PA(KN)
INTEGER(KIND=JPIM) :: J
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('JFH_VIF2',0,ZHOOK_HANDLE)
DO J=1,KN
  PA(J)=MIN(1.0_JPRB,MAX(PA(J),-1.0_JPRB))
ENDDO
!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('JFH_VIF2',1,ZHOOK_HANDLE)
END SUBROUTINE JFH_VIF2

!------------------------------------------------------------------
! The following 2 subroutines are temporary for linking to libmassvp4.a

#ifdef RS6K

@process NOEXTNAME
SUBROUTINE VEXP_(A,B,N)
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
INTEGER(KIND=JPIM) :: N
REAL(KIND=JPRB) :: A(N),B(N)
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('VEXP_',0,ZHOOK_HANDLE)
CALL VEXP(A,B,N)
IF (LHOOK) CALL DR_HOOK('VEXP_',1,ZHOOK_HANDLE)
END 

@process NOEXTNAME
SUBROUTINE VASIN_(P_A,P_B,K_N)
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
INTEGER(KIND=JPIM) :: K_N
REAL(KIND=JPRB) :: P_A(K_N),P_B(K_N)
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('VASIN_',0,ZHOOK_HANDLE)
CALL VASIN(P_A,P_B,K_N)
IF (LHOOK) CALL DR_HOOK('VASIN_',1,ZHOOK_HANDLE)
END 

#endif
