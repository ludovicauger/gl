SUBROUTINE CP_PTRSLB1(KSLB1U9,KSLB1V9,KSLB1T9,KSLB1VD9,KSLB1GFL9)

!**** *CP_PTRSLB1*

!     Purpose.
!     --------
!      Compute local versions of pointers for buffer "SLBUF1"

!**   Interface.
!     ----------
!        *CALL* *CP_PTRSLB1(...)*

!        Explicit arguments :
!        --------------------
!         KSLB1[X]9: output pointer for variable [X]   (output)

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------

!     Author.
!     -------
!      K. Yessad after code in CPG (Feb 2011)

!     Modifications
!     -------------
!     End Modifications
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK    ,DR_HOOK

USE YOMDYN   , ONLY : YRDYN
USE PTRSLB1  , ONLY : &
 & MSLB1T9  ,MSLB1V9  ,MSLB1U9  ,MSLB1VD9 ,MSLB1GFL9 , &
 & MSLB1TF9 ,MSLB1VF9 ,MSLB1UF9 ,MSLB1VDF9,MSLB1GFLF9, &
 & MSLB1U0  ,MSLB1V0  ,MSLB1T0  ,MSLB1VD0

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(OUT)   :: KSLB1U9
INTEGER(KIND=JPIM),INTENT(OUT)   :: KSLB1V9
INTEGER(KIND=JPIM),INTENT(OUT)   :: KSLB1T9
INTEGER(KIND=JPIM),INTENT(OUT)   :: KSLB1VD9
INTEGER(KIND=JPIM),INTENT(OUT)   :: KSLB1GFL9

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
ASSOCIATE(NWLAG=>YRDYN%NWLAG, NTLAG=>YRDYN%NTLAG, NSVDLAG=>YRDYN%NSVDLAG, &
 & NSPLTHOI=>YRDYN%NSPLTHOI, LSPLTHOIGFL=>YRDYN%LSPLTHOIGFL)
IF (LHOOK) CALL DR_HOOK('CP_PTRSLB1',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

! * U,V components
IF (NWLAG == 4) THEN
  KSLB1U9  = MSLB1U0
  KSLB1V9  = MSLB1V0
ELSE
  IF (NSPLTHOI /= 0) THEN
    KSLB1U9  = MSLB1UF9
    KSLB1V9  = MSLB1VF9
  ELSE
    KSLB1U9  = MSLB1U9
    KSLB1V9  = MSLB1V9
  ENDIF
ENDIF
! * temperature
IF (NTLAG == 4) THEN
  KSLB1T9  = MSLB1T0
ELSE
  IF (NSPLTHOI /= 0) THEN
    KSLB1T9  = MSLB1TF9
  ELSE
    KSLB1T9  = MSLB1T9
  ENDIF
ENDIF
! * vertical divergence
IF (NSVDLAG == 4) THEN
  KSLB1VD9 = MSLB1VD0
ELSE
  IF (NSPLTHOI /= 0) THEN
    KSLB1VD9 = MSLB1VDF9
  ELSE
    KSLB1VD9 = MSLB1VD9
  ENDIF
ENDIF
! * GFL arrays
IF (LSPLTHOIGFL.OR.(NSPLTHOI /= 0)) THEN
  KSLB1GFL9= MSLB1GFLF9
ELSE
  KSLB1GFL9= MSLB1GFL9
ENDIF  

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CP_PTRSLB1',1,ZHOOK_HANDLE)
END ASSOCIATE
END SUBROUTINE CP_PTRSLB1
