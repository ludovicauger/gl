SUBROUTINE cvarbcinad
!-----------------------------------------------------------------------
!   CVARBCINAD - Adjoint inverse change-of-variable for variational bias 
!   parameters

!   Purpose.
!   --------
!   Applies inverse change-of-variable to the control vector section
!   associated with the observation bias parameters

!   Interface.
!   ----------
!   CALL cvarbcinad ()

!   Implicit input:
!      YVARBC

!   Implicit output:
!      YVARBC

!   Author.
!   -------
!   Dick Dee (ECMWF)

!   Modifications.
!   --------------
!   Original       : 19-Mar-2004
!   P.Burton       : 29-Sep-2004 LVARBC cleanup and
!                                 changed MPL_ALLREDUCE to LDREPROD=.true.
!   G. Mozdzynski  : 03-Jun-2009 VarBC reproducibility rework
!   T. Wilhelmsson : 26-Feb-2010 More VarBC reproducibility rework
!   A. Geer        : 10-Sep-2010 Even more VarBC reproducibility rework
!-----------------------------------------------------------------------

USE parkind1, ONLY : JPIM, JPRB
USE yomhook,  ONLY : lhook, dr_hook
USE varbc_setup, ONLY : YVARBC, NOBGROUP, JPMXNPARAM

IMPLICIT NONE

INTEGER(KIND=JPIM) :: jg, jp, inp
REAL(KIND=JPRB)    :: zp(JPMXNPARAM)
REAL(KIND=JPRB)    :: zhook_handle

IF (lhook) CALL DR_HOOK('CVARBCINAD',0,zhook_handle)

CALL GSTATS(1447,0)
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(jg,inp,jp,zp)
DO jg = 1, NOBGROUP
  inp = YVARBC(jg)%NPARAM
  DO jp = 1, inp
    zp(jp) = SUM(YVARBC(jg)%ACVARIN(jp,:) * YVARBC(jg)%APARAMS(1:inp))
  ENDDO
  YVARBC(jg)%APARAMS = zp(1:inp)
ENDDO
!$OMP END PARALLEL DO
CALL GSTATS(1447,1)

IF (lhook) CALL DR_HOOK('CVARBCINAD',1,zhook_handle)

END SUBROUTINE cvarbcinad
