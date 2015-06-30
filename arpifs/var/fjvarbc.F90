SUBROUTINE FJVARBC ( PFJPCOST, PCVPARAM, PCVGRAD, KNCVPARAM )
!-----------------------------------------------------------------------
!   FJVARBC - Cost associated with variational bias parameters

!   Purpose.
!   --------
!   Calculates contribution to the cost function and gradient of the
!   control vector parameters associated with variational bias correction

!   Interface.
!   ----------
!   CALL fjvarbc ( pfjpcost, pcvparam, pcvgrad, kncvparam )

!   Input arguments:
!      pcvparam  = parameter segment of the control vector
!      kncvparam = length of pcvparam

!   Output arguments:
!      pfjpcost  = cost associated with the background term
!      pcvgrad   = gradient of pfjpcost wrt the control parameters

!   Implicit input:
!      YVARBC

!   Author.
!   -------
!   Dick Dee (ECMWF)

!   Modifications.
!   --------------
!   Original    2004/03/19
!        P.Burton :  29-09-04 LVARBC cleanup
!        D. Dee   :  28-11-07 Use LLBKGCON flag
!-----------------------------------------------------------------------

USE PARKIND1, ONLY : JPIM, JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
USE VARBC_TABLE, ONLY : YVARBC
USE VARBC_SETUP, ONLY : NOBGROUP, NOBPARAM, JPMXNPARAM

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KNCVPARAM 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PFJPCOST 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCVPARAM(KNCVPARAM) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCVGRAD(KNCVPARAM) 

INTEGER(KIND=JPIM) :: JG, JP, IBEG, IEND, INPARAM
REAL(KIND=JPRB)    :: ZDB(JPMXNPARAM), ZFJPGRAD(JPMXNPARAM)
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

#include "abor1.intfb.h"

! For now, only obs bias parameters are allowed
! ---------------------------------------------
IF (LHOOK) CALL DR_HOOK('FJVARBC',0,ZHOOK_HANDLE)
IF (KNCVPARAM/=NOBPARAM) CALL ABOR1('FJVARBC: kncvparam/=NOBPARAM')

PFJPCOST = 0.0_JPRB
PCVGRAD  = 0.0_JPRB

IBEG = 1
DO JG = 1, NOBGROUP

  INPARAM = YVARBC(JG)%NPARAM
  IEND = IBEG + INPARAM - 1

  IF (YVARBC(JG)%LLBKGCON) THEN  ! Apply background constraint for this group

!   Compute zdb = B^-1/2 * L^-1 * cvparam
!   -------------------------------------
    DO JP = 1, INPARAM
      ZDB(JP) = SUM(YVARBC(JG)%ACVARIN(JP,:)*PCVPARAM(IBEG:IEND)) / &
                                & YVARBC(JG)%BKGERR(JP)
    ENDDO

!   Cost contribution for this group is 1/2 * zdb^T * zdb 
!   ---------------------------------------------------
    PFJPCOST = PFJPCOST + 0.5_JPRB*SUM(ZDB(1:INPARAM)*ZDB(1:INPARAM))

!   Gradient contribution for this group is  (B^-1/2 * L^-1)^T * zdb
!   -------------------------------------------------------------------
    DO JP = 1, INPARAM
      ZDB(JP) = ZDB(JP)/YVARBC(JG)%BKGERR(JP)
    ENDDO
    DO JP = 1, INPARAM
      ZFJPGRAD(JP) = SUM(YVARBC(JG)%ACVARIN(JP,:)*ZDB(1:INPARAM))
    ENDDO

    PCVGRAD(IBEG:IEND) = ZFJPGRAD(1:INPARAM)
        
  ENDIF

  IBEG = IEND + 1

ENDDO
IF (LHOOK) CALL DR_HOOK('FJVARBC',1,ZHOOK_HANDLE)

END SUBROUTINE FJVARBC
