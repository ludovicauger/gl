SUBROUTINE ADD3TO5

!**** *ADD5TO3* - ROUTINE TO ADD SP5 AND SP3 SPECTRAL ARRAYS

!     PURPOSE.
!     --------

!**   INTERFACE.
!     ----------
!        *CALL* *ADD3TO5*

!        IMPLICIT ARGUMENTS :  SP5Ax and SPAx
!        --------------------

!     METHOD.
!     -------

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!      J.N. Thepaut based on ADD5TO3  *ECMWF*
!      ORIGINAL : 94-07-29

!     MODIFICATIONS.
!     --------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      M.Hamrud      01-Dec-2003 CY28R1 Cleaning
!     ------------------------------------------------------------------
!        O.Riviere     23-Nov-10 Sum on SPGFL done only if pointer allocated

USE PARKIND1 , ONLY : JPRB
USE YOMHOOK  , ONLY : LHOOK,   DR_HOOK
USE YOMDIMF  , ONLY : NFD2D
USE YOMMP    , ONLY : YRMP
USE YOMSP    , ONLY : SPA2, SPVOR, SPDIV, SPT, SPGFL, SPA1
USE YOMSP5   , ONLY : SP5A2, SP5VOR, SP5DIV, SP5T, SP5GFL, SP5A1  
USE YOMCT0   , ONLY : LELAM
USE YOM_YGFL , ONLY : YGFL

IMPLICIT NONE

REAL(KIND=JPRB) :: ZHOOK_HANDLE
!     ------------------------------------------------------------------

!*    1.    ADD SP5Ax to SPAx.
!           ------------------

ASSOCIATE(NPSP=>YRMP%NPSP)
IF (LHOOK) CALL DR_HOOK('ADD3TO5',0,ZHOOK_HANDLE)
SP5VOR(:,:) = SPVOR(:,:) + SP5VOR(:,:)
SP5DIV(:,:) = SPDIV(:,:) + SP5DIV(:,:)
SP5T(:,:)   = SPT(:,:)   + SP5T(:,:)
IF (YGFL%NUMSPFLDS>0) THEN
  SP5GFL(:,:,:)   = SPGFL(:,:,:)   + SP5GFL(:,:,:)
ENDIF
IF(NPSP == 1) THEN
  SP5A2(:,1:NFD2D) = SPA2(:,1:NFD2D) + SP5A2(:,1:NFD2D)
ENDIF

IF (LELAM) SP5A1(:,:) = SPA1(:,:) + SP5A1(:,:)

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ADD3TO5',1,ZHOOK_HANDLE)
END ASSOCIATE
END SUBROUTINE ADD3TO5
