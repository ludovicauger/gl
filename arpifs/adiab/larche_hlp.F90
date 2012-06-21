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
!     ------------------------------------------------------------------
#endif

#ifdef RS6K
! @process OPT(3),STRICT
#endif
SUBROUTINE JFH_VMOD(PF,PC,KN)
#include "tsmbkind.h"
!     USE XLF_FP_UTIL
!     ------------------------------------------------------------------
IMPLICIT NONE
! * DUMMY:
INTEGER_M,INTENT(IN) :: KN
REAL_B,INTENT(INOUT) :: PF(KN)
REAL_B,INTENT(IN)    :: PC
! * LOCAL:
INTEGER_M :: JI
REAL_B :: ZT,ZX
! * PARAMETER:
REAL_B :: PPRND
PARAMETER(PPRND=2.0_JPRB**52+2.0_JPRB**51)
!     ------------------------------------------------------------------
!     MODE=SET_ROUND_MODE(FP_RND_RN)
DO JI=1,KN
  ZT=PF(JI)*(_ONE_/PC)
  ZX=ZT-SIGN(_HALF_,ZT)
  ZT=ZT-((PPRND+ZX)-PPRND)
  PF(JI)=PC*ZT
ENDDO
!     MODE=SET_ROUND_MODE(MODE)
!     ------------------------------------------------------------------
END SUBROUTINE JFH_VMOD

#ifdef RS6K
@process OPT(3),NOSTRICT
#endif
SUBROUTINE JFH_VIF2(PA,KN)
#include "tsmbkind.h"
!     ------------------------------------------------------------------
IMPLICIT NONE
! * DUMMY:
INTEGER_M,INTENT(IN) :: KN
REAL_B,INTENT(INOUT) :: PA(KN)
! * LOCAL:
INTEGER_M :: J
!     ------------------------------------------------------------------
DO J=1,KN
  PA(J)=MIN(_ONE_,MAX(PA(J),-1.0_JPRB))
ENDDO
!     ------------------------------------------------------------------
RETURN
END SUBROUTINE JFH_VIF2

!------------------------------------------------------------------
! The following 2 subroutines are temporary for linking to libmassvp4.a

#ifdef RS6K

@process NOEXTNAME
SUBROUTINE VEXP_(A,B,N)
#include "tsmbkind.h"
INTEGER_M :: N
REAL_B :: A(N),B(N)
CALL VEXP(A,B,N)
RETURN
END 

@process NOEXTNAME
SUBROUTINE VASIN_(A,B,N)
#include "tsmbkind.h"
INTEGER_M :: N
REAL_B :: A(N),B(N)
CALL VASIN(A,B,N)
RETURN
END 

#endif
