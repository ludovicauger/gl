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
!      YVARBC
!
!   Implicit output:
!      YVARBC
!
!   Author.
!   -------
!   Dick Dee (ECMWF)
!
!   Modifications.
!   --------------
!   Original    2004/03/19
!        P.Burton :  29-09-04 LVARBC cleanup and
!                             changed MPL_ALLREDUCE to LDREPROD=.true.
!-----------------------------------------------------------------------

USE parkind1, ONLY : JPIM, JPRB
USE yomhook,  ONLY : lhook, dr_hook
USE yomvarbc, ONLY : YVARBC, NOBGROUP, NOBPARAM, JPMXNPARAM
USE YOMVAR, ONLY : LREPRO4DVAR
USE mpl_module

IMPLICIT NONE

INTEGER(KIND=JPIM) :: jg, jp, inp, ibeg, iend
REAL(KIND=JPRB)    :: zp(JPMXNPARAM)
REAL(KIND=JPRB)    :: zhook_handle

REAL(KIND=JPRB), ALLOCATABLE :: zparams(:)

IF (lhook) CALL DR_HOOK('CVARBCINAD',0,zhook_handle)
ALLOCATE(zparams(NOBPARAM))
ibeg = 1
DO jg = 1, NOBGROUP
  iend = ibeg + YVARBC(jg)%NPARAM - 1
  zparams(ibeg:iend) = YVARBC(jg)%APARAMS
  ibeg = iend + 1
ENDDO
IF(.NOT.LREPRO4DVAR)CALL MPL_ALLREDUCE(zparams, 'sum', ldreprod=.true.,CDSTRING='CVARBCINAD:')
ibeg = 1
DO jg = 1, NOBGROUP
  iend = ibeg + YVARBC(jg)%NPARAM - 1
  YVARBC(jg)%APARAMS = zparams(ibeg:iend)
  ibeg = iend + 1
ENDDO
DEALLOCATE(zparams)

DO jg = 1, NOBGROUP
  inp = YVARBC(jg)%NPARAM
  DO jp = 1, inp
    zp(jp) = SUM(YVARBC(jg)%ACVARIN(jp,:) * YVARBC(jg)%APARAMS(1:inp))
  ENDDO
  YVARBC(jg)%APARAMS = zp(1:inp)
ENDDO
IF (lhook) CALL DR_HOOK('CVARBCINAD',1,zhook_handle)

END SUBROUTINE cvarbcinad
