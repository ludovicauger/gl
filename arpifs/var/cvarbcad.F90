SUBROUTINE cvarbcad
!-----------------------------------------------------------------------
!   CVARBCAD - Adjoint change-of-variable for variational bias parameters
!
!   Purpose.
!   --------
!   Applies change-of-variable to the control vector section
!   associated with the observation bias parameters
!
!   Interface.
!   ----------
!   CALL cvarbcad ()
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
USE yomvarbc, ONLY : yvarbc, nobgroup, mxnparam, nobparam
USE mpl_module

IMPLICIT NONE

INTEGER(KIND=JPIM) :: ibeg, iend, jg, jp, inp
REAL(KIND=JPRB)    :: zp(mxnparam)
REAL(KIND=JPRB)    :: zhook_handle

REAL(KIND=JPRB), ALLOCATABLE :: zparams(:)

! Sum across processors

IF (lhook) CALL DR_HOOK('CVARBCAD',0,zhook_handle)
ALLOCATE(zparams(nobparam))
ibeg = 1
DO jg = 1, nobgroup
  iend = ibeg + yvarbc(jg)%nparam - 1
  zparams(ibeg:iend) = yvarbc(jg)%params
  ibeg = iend + 1
ENDDO
CALL MPL_ALLREDUCE(zparams, 'sum', ldreprod=.false.,CDSTRING='CVARBCAD:')
ibeg = 1
DO jg = 1, nobgroup
  iend = ibeg + yvarbc(jg)%nparam - 1
  yvarbc(jg)%params = zparams(ibeg:iend)
  ibeg = iend + 1
ENDDO
DEALLOCATE(zparams)

DO jg = 1, nobgroup
  inp = yvarbc(jg)%nparam
  zp(1:inp) = yvarbc(jg)%params + yvarbc(jg)%param5 - yvarbc(jg)%param0  
  DO jp = 1, inp
    yvarbc(jg)%params(jp) = SUM(yvarbc(jg)%chgvar(jp,:) * zp(1:inp))
  ENDDO
ENDDO
IF (lhook) CALL DR_HOOK('CVARBCAD',1,zhook_handle)

END SUBROUTINE cvarbcad
