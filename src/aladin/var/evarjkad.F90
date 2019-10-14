SUBROUTINE EVARJKAD(YDMP,YDSP)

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
USE YEMJK    , ONLY : VAJKGRASP,VAJKGRAVOR,VAJKGRADIV,VAJKGRAT,VAJKGRAQ
USE SPECTRAL_FIELDS_DATA, ONLY: SPECTRAL_FIELD

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(TMP)  , INTENT(INOUT) :: YDMP
TYPE(SPECTRAL_FIELD), INTENT(INOUT)  :: YDSP
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('EVARJKAD',0,ZHOOK_HANDLE)
ASSOCIATE( &
 & NPSP=>YDMP%NPSP)
!     ------------------------------------------------------------------

!*       1.    Add  the gradient
!              ------------------

YDSP%VOR(:,:) = YDSP%VOR(:,:) + VAJKGRAVOR(:,:)
YDSP%DIV(:,:) = YDSP%DIV(:,:) + VAJKGRADIV(:,:)
YDSP%T  (:,:) = YDSP%T(:,:)   + VAJKGRAT(:,:)
YDSP%Q  (:,:) = YDSP%Q(:,:)   + VAJKGRAQ(:,:)

IF(NPSP == 1) THEN
  YDSP%SP(:) = YDSP%SP(:) + VAJKGRASP(:)
ENDIF

!     ------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('EVARJKAD',1,ZHOOK_HANDLE)
END SUBROUTINE EVARJKAD
