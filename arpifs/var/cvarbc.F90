SUBROUTINE CVARBC
!-----------------------------------------------------------------------
!   CVARBC - Change-of-variable for variational bias parameters

!   Purpose.
!   --------
!   Applies change-of-variable to the control vector section
!   associated with the observation bias parameters

!   Interface.
!   ----------
!   CALL cvarbc ()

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
!        P.Burton :  29-09-04 LVARBC cleanup
!-----------------------------------------------------------------------

USE PARKIND1,    ONLY : JPIM, JPRB
USE YOMHOOK,     ONLY : LHOOK, DR_HOOK
USE YOMJG,       ONLY : JB_STRUCT
USE VARBC_TABLE, ONLY : YVARBC
USE VARBC_SETUP, ONLY : NOBGROUP, JPMXNPARAM

IMPLICIT NONE

INTEGER(KIND=JPIM) :: JG, JP, INP
REAL(KIND=JPRB)    :: ZP(JPMXNPARAM)
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('CVARBC',0,ZHOOK_HANDLE)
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
IF (LHOOK) CALL DR_HOOK('CVARBC',1,ZHOOK_HANDLE)

END SUBROUTINE CVARBC
