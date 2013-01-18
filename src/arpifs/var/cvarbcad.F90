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
USE YOMJG,  ONLY : JB_STRUCT ! LSUBBG

IMPLICIT NONE

INTEGER(KIND=JPIM) :: jg, jp, inp
REAL(KIND=JPRB)    :: zp(JPMXNPARAM)
REAL(KIND=JPRB)    :: zhook_handle

IF (lhook) CALL DR_HOOK('CVARBCAD',0,zhook_handle)

DO jg = 1, NOBGROUP
  inp = YVARBC(jg)%NPARAM
  IF (JB_STRUCT%JB_DATA%LSUBBG) THEN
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
