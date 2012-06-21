SUBROUTINE cvarbcinad
!-----------------------------------------------------------------------
!   CVARBCINAD - Adjoint inverse change-of-variable for variational bias 
!   parameters
!
!   Purpose.
!   --------
!   Applies inverse change-of-variable to the control vector section
!   associated with the observation bias parameters
!
!   Interface.
!   ----------
!   CALL cvarbcinad ()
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
USE yomvarbc, ONLY : yvarbc, nobgroup, nobparam, mxnparam
USE mpl_module

IMPLICIT NONE

INTEGER(KIND=JPIM) :: jg, jp, inp, ibeg, iend
REAL(KIND=JPRB)    :: zp(mxnparam)
REAL(KIND=JPRB)    :: zhook_handle

REAL(KIND=JPRB), ALLOCATABLE :: zparams(:)

IF (lhook) CALL DR_HOOK('CVARBCINAD',0,zhook_handle)
ALLOCATE(zparams(nobparam))
ibeg = 1
DO jg = 1, nobgroup
  iend = ibeg + yvarbc(jg)%nparam - 1
  zparams(ibeg:iend) = yvarbc(jg)%params
  ibeg = iend + 1
ENDDO
CALL MPL_ALLREDUCE(zparams, 'sum', ldreprod=.false.,CDSTRING='CVARBCINAD:')
ibeg = 1
DO jg = 1, nobgroup
  iend = ibeg + yvarbc(jg)%nparam - 1
  yvarbc(jg)%params = zparams(ibeg:iend)
  ibeg = iend + 1
ENDDO
DEALLOCATE(zparams)

DO jg = 1, nobgroup
  inp = yvarbc(jg)%nparam
  DO jp = 1, inp
    zp(jp) = SUM(yvarbc(jg)%cvarin(jp,:) * yvarbc(jg)%params(1:inp))
  ENDDO
  yvarbc(jg)%params = zp(1:inp)
ENDDO
IF (lhook) CALL DR_HOOK('CVARBCINAD',1,zhook_handle)

END SUBROUTINE cvarbcinad
