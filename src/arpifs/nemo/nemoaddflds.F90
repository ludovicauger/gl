SUBROUTINE NEMOADDFLDS( KSTGLO, KIDIA, KFDIA, PSST, PTSK )
!
!**** *NEMOADDFLDS*  - Accumulate flux data to be sent to the ocean and sea ice models
!
!     Purpose.
!     --------
!       UPDATE DIAGNOSTICS FIELDS TO BE SENT TO THE OCEAN
!
!**   Interface.
!     ----------
!       *CALL*  *NEMOADDFLDS(KSTGLO, KIDIA, KFDIA, PSST, PTSK)
!
!     Input:
!     -----
!
!     Output:
!     ------
!
!     Method:
!     ------
!       
!     Externals:
!     ---------
!
!     Reference:
!     ---------
!
!     Author:
!     -------
!
!     Modifications.
!     --------------
!
!     -----------------------------------------------------------
USE PARKIND1  ,ONLY : JPIM     ,JPRB, JPRD
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMMCC   , ONLY : YRMCC

IMPLICIT NONE

INTEGER(KIND=JPIM), INTENT(IN) :: KSTGLO, KIDIA, KFDIA
REAL(KIND=JPRD),INTENT(IN), DIMENSION(KIDIA:KFDIA) :: &
     & PSST, PTSK


REAL(KIND=JPRB)    :: ZHOOK_HANDLE

INTEGER(KIND=JPIM) :: IST,IEND

!     -----------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('NEMOADDFLDS',0,ZHOOK_HANDLE)
ASSOCIATE(&
 & LNEMOCOUP=>YRMCC%LNEMOCOUP, LCOUPSIM=>YRMCC%LCOUPSIM, &
 & TSK_ATM=>YRMCC%TSK_ATM,SST_ATM=>YRMCC%SST_ATM)

IF (LNEMOCOUP) THEN

   IST  = KSTGLO - 1 + KIDIA
   IEND = KSTGLO - 1 + KFDIA
   SST_ATM(IST:IEND) = PSST(:)
   TSK_ATM(IST:IEND) = PTSK(:)

ENDIF

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('NEMOADDFLDS',1,ZHOOK_HANDLE)

END SUBROUTINE NEMOADDFLDS
