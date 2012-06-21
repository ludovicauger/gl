SUBROUTINE EGT10(KPROMA,KGT1,KFGPUA,PGT1)

!**** *EGT10* - set GT1 table to zero.

!     Purpose.
!     --------
!          Security for the NH-SI part not to work on non initialized variables
!**   Interface.
!     ----------

!        Explicit arguments :  KPROMA : horizontal dimension
!        --------------------  KGT1   : dimension of gt1 fields
!                              KFGPUA : dimension of gp gt1 fields
!                              PGT1   : gt1 table

!        Implicit arguments :  none.
!        --------------------

!     Method.
!     -------
!             see documentation

!     Externals.
!     ----------

!     Reference.
!     ----------

!     Author.
!     -------
!        Radmila Bubnova  CNRM/GMAP/EXT

!        Original : June 1996
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KGT1 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFGPUA 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGT1(KPROMA,KGT1+KFGPUA) 
!     DUMMY REAL ARRAY
INTEGER(KIND=JPIM) :: IGT1D, JLEV, JROF
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

!     1. Fill by zero.
!     ----------------

IF (LHOOK) CALL DR_HOOK('EGT10',0,ZHOOK_HANDLE)
IGT1D = KGT1 + KFGPUA
DO JROF = 1, KPROMA
  DO JLEV = 1, IGT1D
    PGT1(JROF,JLEV) = 0.0_JPRB
  ENDDO
ENDDO

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('EGT10',1,ZHOOK_HANDLE)
END SUBROUTINE EGT10

