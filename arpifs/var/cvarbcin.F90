SUBROUTINE CVARBCIN
!-----------------------------------------------------------------------
!   CVARBCIN - Inverse change-of-variable for variational bias parameters

!   Purpose.
!   --------
!   Applies inverse change-of-variable to the control vector section
!   associated with the observation bias parameters

!   Interface.
!   ----------
!   CALL cvarbcin ()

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

IF (LHOOK) CALL DR_HOOK('CVARBCIN',0,ZHOOK_HANDLE)

CALL GSTATS(1446,0)
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JG,INP,JP,ZP)
DO JG = 1, NOBGROUP
  INP = YVARBC(JG)%NPARAM

  DO JP = 1, INP
    ZP(JP) = SUM(YVARBC(JG)%ACVARIN(JP,:) * YVARBC(JG)%APARAMS(1:INP))
  ENDDO

  IF (JB_STRUCT%JB_DATA%LSUBBG) THEN
    YVARBC(JG)%APARAMS = ZP(1:INP) + YVARBC(JG)%APARAM0 - YVARBC(JG)%APARAM5  
  ELSE
    YVARBC(JG)%APARAMS = ZP(1:INP)
  ENDIF
ENDDO
!$OMP END PARALLEL DO
CALL GSTATS(1446,1)

IF (LHOOK) CALL DR_HOOK('CVARBCIN',1,ZHOOK_HANDLE)

END SUBROUTINE CVARBCIN
