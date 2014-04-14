SUBROUTINE EVARJKAD

!**** *EVARJKAD*  - adds the gradient to SP arrays.                

!     Purpose.
!     --------
!     variational assimilation 

!**   Interface.
!     ----------
!        *CALL* *EVARJKAD

!        Implicit arguments :      The state variables of the model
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
!        Vincent Guidard & Claude Fischer  *CNRM/GMAP* 

!     Modifications.
!     --------------
!        Original :     01-Apr-2004
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMSP    , ONLY : SPVOR   ,SPDIV   , SPT      ,SPQ      ,SPSP
USE YOMMP    , ONLY : YRMP   
USE YEMJK    , ONLY : VAJKGRASP,VAJKGRAVOR,VAJKGRADIV,VAJKGRAT,VAJKGRAQ

!     ------------------------------------------------------------------

IMPLICIT NONE

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
ASSOCIATE(NPSP=>YRMP%NPSP)
IF (LHOOK) CALL DR_HOOK('EVARJKAD',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!*       1.    Add  the gradient
!              ------------------

SPVOR(:,:) = SPVOR(:,:) + VAJKGRAVOR(:,:)
SPDIV(:,:) = SPDIV(:,:) + VAJKGRADIV(:,:)
SPT  (:,:) = SPT(:,:)   + VAJKGRAT(:,:)
SPQ  (:,:) = SPQ(:,:)   + VAJKGRAQ(:,:)

IF(NPSP == 1) THEN
  SPSP(:) = SPSP(:) + VAJKGRASP(:)
ENDIF

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('EVARJKAD',1,ZHOOK_HANDLE)
END ASSOCIATE
END SUBROUTINE EVARJKAD
