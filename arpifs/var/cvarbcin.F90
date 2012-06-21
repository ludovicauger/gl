SUBROUTINE cvarbcin
!-----------------------------------------------------------------------
!   CVARBCIN - Inverse change-of-variable for variational bias parameters
!
!   Purpose.
!   --------
!   Applies inverse change-of-variable to the control vector section
!   associated with the observation bias parameters
!
!   Interface.
!   ----------
!   CALL cvarbcin ()
!
!   Implicit input:
!      yvarbc
!
!   Implicit output:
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
USE yomhook,  ONLY : lhook, dr_hook
USE yomvarbc, ONLY : yvarbc, nobgroup, mxnparam

IMPLICIT NONE

INTEGER(KIND=JPIM) :: jg, jp, inp
REAL(KIND=JPRB)    :: zp(mxnparam)
REAL(KIND=JPRB)    :: zhook_handle

IF (lhook) CALL DR_HOOK('CVARBCIN',0,zhook_handle)
DO jg = 1, nobgroup
  inp = yvarbc(jg)%nparam
  DO jp = 1, inp
    zp(jp) = SUM(yvarbc(jg)%cvarin(jp,:) * yvarbc(jg)%params(1:inp))
  ENDDO
  yvarbc(jg)%params = zp(1:inp) + yvarbc(jg)%param0 - yvarbc(jg)%param5  
ENDDO
IF (lhook) CALL DR_HOOK('CVARBCIN',1,zhook_handle)

END SUBROUTINE cvarbcin
