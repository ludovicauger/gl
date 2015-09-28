SUBROUTINE EVARJKAD(YDMP)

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
!        O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE YOMMP    , ONLY : TMP
USE PARKIND1  ,ONLY : JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMSP    , ONLY : SPA3
USE YEMJK    , ONLY : VAJKGRASP,VAJKGRAVOR,VAJKGRADIV,VAJKGRAT,VAJKGRAQ

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(TMP)  , INTENT(INOUT) :: YDMP
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('EVARJKAD',0,ZHOOK_HANDLE)
ASSOCIATE( &
 & NPSP=>YDMP%NPSP)
!     ------------------------------------------------------------------

!*       1.    Add  the gradient
!              ------------------

SPA3%VOR(:,:) = SPA3%VOR(:,:) + VAJKGRAVOR(:,:)
SPA3%DIV(:,:) = SPA3%DIV(:,:) + VAJKGRADIV(:,:)
SPA3%T  (:,:) = SPA3%T(:,:)   + VAJKGRAT(:,:)
SPA3%Q  (:,:) = SPA3%Q(:,:)   + VAJKGRAQ(:,:)

IF(NPSP == 1) THEN
  SPA3%SP(:) = SPA3%SP(:) + VAJKGRASP(:)
ENDIF

!     ------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('EVARJKAD',1,ZHOOK_HANDLE)
END SUBROUTINE EVARJKAD
