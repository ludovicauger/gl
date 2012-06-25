SUBROUTINE cvarbcad
!-----------------------------------------------------------------------
!   CVARBCAD - Adjoint change-of-variable for variational bias parameters

!   Purpose.
!   --------
!   Applies change-of-variable to the control vector section
!   associated with the observation bias parameters

!   Interface.
!   ----------
!   CALL cvarbcad ()

!   Implicit input:
!      YVARBC

!   Implicit output:
!      YVARBC

!   Author.
!   -------
!   Dick Dee (ECMWF)

!   Modifications.
!   --------------
!   Original    2004/03/19
!        P.Burton :  29-09-04 LVARBC cleanup and
!                             changed MPL_ALLREDUCE to LDREPROD=.true.
!-----------------------------------------------------------------------

USE parkind1, ONLY : JPIM, JPRB
USE yomhook,  ONLY : lhook, dr_hook
USE varbc_setup, ONLY : YVARBC, NOBGROUP, JPMXNPARAM, NOBPARAM
USE YOMVAR, ONLY : LREPRO4DVAR
USE YOMJG   , ONLY : LSUBBG
USE mpl_module

IMPLICIT NONE

INTEGER(KIND=JPIM) :: ibeg, iend, jg, jp, inp
REAL(KIND=JPRB)    :: zp(JPMXNPARAM)
REAL(KIND=JPRB)    :: zhook_handle

REAL(KIND=JPRB), ALLOCATABLE :: zparams(:)

! Sum across processors

IF (lhook) CALL DR_HOOK('CVARBCAD',0,zhook_handle)
ALLOCATE(zparams(NOBPARAM))
ibeg = 1
DO jg = 1, NOBGROUP
  iend = ibeg + YVARBC(jg)%NPARAM - 1
  zparams(ibeg:iend) = YVARBC(jg)%APARAMS
  ibeg = iend + 1
ENDDO
IF(.NOT.LREPRO4DVAR)THEN
  CALL GSTATS(517,0)
  CALL MPL_ALLREDUCE(zparams, 'sum', ldreprod=.true.,CDSTRING='CVARBCAD:')
  CALL GSTATS(517,1)
ENDIF
ibeg = 1
DO jg = 1, NOBGROUP
  iend = ibeg + YVARBC(jg)%NPARAM - 1
  YVARBC(jg)%APARAMS = zparams(ibeg:iend)
  ibeg = iend + 1
ENDDO
DEALLOCATE(zparams)

DO jg = 1, NOBGROUP
  inp = YVARBC(jg)%NPARAM
  IF (LSUBBG) THEN
    zp(1:inp) = YVARBC(jg)%APARAMS + YVARBC(jg)%APARAM5 - YVARBC(jg)%APARAM0  
  ELSE
    zp(1:inp) = YVARBC(jg)%APARAMS
  ENDIF
  DO jp = 1, inp
    YVARBC(jg)%APARAMS(jp) = SUM(YVARBC(jg)%ACHGVAR(jp,:) * zp(1:inp))
  ENDDO
ENDDO
IF (lhook) CALL DR_HOOK('CVARBCAD',1,zhook_handle)

END SUBROUTINE cvarbcad
