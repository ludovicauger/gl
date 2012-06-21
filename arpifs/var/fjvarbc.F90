SUBROUTINE fjvarbc ( pfjpcost, pcvparam, pcvgrad, kncvparam )
!-----------------------------------------------------------------------
!   FJVARBC - Cost associated with variational bias parameters
!
!   Purpose.
!   --------
!   Calculates contribution to the cost function and gradient of the
!   control vector parameters associated with variational bias correction
!
!   Interface.
!   ----------
!   CALL fjvarbc ( pfjpcost, pcvparam, pcvgrad, kncvparam )
!
!   Input arguments:
!      pcvparam  = parameter segment of the control vector
!      kncvparam = length of pcvparam
!
!   Output arguments:
!      pfjpcost  = cost associated with the background term
!      pcvgrad   = gradient of pfjpcost wrt the control parameters
!
!   Implicit input:
!      yvarbc
!
!   Author.
!   -------
!   Dick Dee (ECMWF)
!
!   Modifications.
!   --------------
!   Original    2004/03/19
!-----------------------------------------------------------------------

USE parkind1, ONLY : JPIM, JPRB
USE yomhook , ONLY : lhook, dr_hook
USE yomvarbc, ONLY : yvarbc, nobgroup, nobparam, mxnparam

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: kncvparam 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: pfjpcost 
REAL(KIND=JPRB)   ,INTENT(IN)    :: pcvparam(kncvparam) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: pcvgrad(kncvparam) 

INTEGER(KIND=JPIM) :: jg, jp, ibeg, iend, inparam, incount
REAL(KIND=JPRB)    :: bkgerr
REAL(KIND=JPRB)    :: zdbeta(mxnparam), zfjpgrad(mxnparam)
REAL(KIND=JPRB)    :: zhook_handle

#include "abor1.intfb.h"

! For now, only obs bias parameters are allowed
! ---------------------------------------------
IF (lhook) CALL dr_hook('FJVARBC',0,zhook_handle)
IF (kncvparam/=nobparam) CALL ABOR1('FJVARBC: kncvparam/=nobparam')

pfjpcost = 0.0_JPRB
pcvgrad  = 0.0_JPRB

! By convention, yvarbc(jg)%bkgerr(jp)<=0 
! means no background constraint for this parameter,
! i.e., infinite background error standard deviation
! --------------------------------------------------
ibeg = 1
DO jg = 1, nobgroup

  incount = yvarbc(jg)%ncount
  inparam = yvarbc(jg)%nparam
  iend = ibeg + inparam - 1

  IF (incount/=0) THEN

!   Compute dbeta = B^-1/2 * L^-1 * cvparam
!   ---------------------------------------
    DO jp = 1, inparam

      zdbeta(jp) = SUM(yvarbc(jg)%cvarin(jp,:)*pcvparam(ibeg:iend))
      bkgerr = yvarbc(jg)%bkgerr(jp)
      IF (bkgerr>0) THEN
        zdbeta(jp) = zdbeta(jp)/bkgerr
      ELSE ! no contribution to cost function
        zdbeta(jp) = 0.0_JPRB
      ENDIF
    ENDDO

!   Cost contribution for this group is dbeta^T * dbeta 
!   ---------------------------------------------------
    pfjpcost = pfjpcost + SUM(zdbeta(1:inparam)*zdbeta(1:inparam))

!   Gradient contribution for this group is 2 * (B^-1/2 * L^-1)^T * dbeta
!   ---------------------------------------------------------------------
    DO jp = 1, inparam
      bkgerr = yvarbc(jg)%bkgerr(jp)
      IF (bkgerr>0) zdbeta(jp) = zdbeta(jp)/bkgerr
    ENDDO
    DO jp = 1, inparam
      zfjpgrad(jp) = 2.0*SUM(yvarbc(jg)%cvarin(jp,:)*zdbeta(1:inparam))
    ENDDO

    pcvgrad(ibeg:iend) = zfjpgrad(1:inparam)

  ENDIF

  ibeg = iend + 1

ENDDO
IF (lhook) CALL dr_hook('FJVARBC',1,zhook_handle)

END SUBROUTINE fjvarbc
