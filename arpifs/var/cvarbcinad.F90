SUBROUTINE CVARBCINAD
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

USE PARKIND1, ONLY : JPIM, JPRB
USE YOMHOOK,  ONLY : LHOOK, DR_HOOK
USE VARBC_TABLE, ONLY : YVARBC
USE VARBC_SETUP, ONLY : NOBGROUP, JPMXNPARAM

IMPLICIT NONE

INTEGER(KIND=JPIM) :: JG, JP, INP
REAL(KIND=JPRB)    :: ZP(JPMXNPARAM)
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('CVARBCINAD',0,ZHOOK_HANDLE)

CALL GSTATS(1447,0)
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(jg,inp,jp,zp)
DO JG = 1, NOBGROUP
  INP = YVARBC(JG)%NPARAM
  DO JP = 1, INP
    ZP(JP) = SUM(YVARBC(JG)%ACVARIN(JP,:) * YVARBC(JG)%APARAMS(1:INP))
  ENDDO
  YVARBC(JG)%APARAMS = ZP(1:INP)
ENDDO
!$OMP END PARALLEL DO
CALL GSTATS(1447,1)

IF (LHOOK) CALL DR_HOOK('CVARBCINAD',1,ZHOOK_HANDLE)

END SUBROUTINE CVARBCINAD
