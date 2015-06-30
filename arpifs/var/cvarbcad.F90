SUBROUTINE CVARBCAD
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

USE PARKIND1,    ONLY : JPIM, JPRB
USE YOMHOOK,     ONLY : LHOOK, DR_HOOK
USE VARBC_TABLE, ONLY : YVARBC
USE VARBC_SETUP, ONLY : NOBGROUP, JPMXNPARAM
USE YOMJG,       ONLY : JB_STRUCT

IMPLICIT NONE

INTEGER(KIND=JPIM) :: JG, JP, INP
REAL(KIND=JPRB)    :: ZP(JPMXNPARAM)
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('CVARBCAD',0,ZHOOK_HANDLE)

DO JG = 1, NOBGROUP
  INP = YVARBC(JG)%NPARAM
  IF (JB_STRUCT%JB_DATA%LSUBBG) THEN
    ZP(1:INP) = YVARBC(JG)%APARAMS + YVARBC(JG)%APARAM5 - YVARBC(JG)%APARAM0  
  ELSE
    ZP(1:INP) = YVARBC(JG)%APARAMS
  ENDIF
  DO JP = 1, INP
    YVARBC(JG)%APARAMS(JP) = SUM(YVARBC(JG)%ACHGVAR(JP,:) * ZP(1:INP))
  ENDDO
ENDDO

IF (LHOOK) CALL DR_HOOK('CVARBCAD',1,ZHOOK_HANDLE)

END SUBROUTINE CVARBCAD
