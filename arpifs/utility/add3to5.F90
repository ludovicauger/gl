SUBROUTINE ADD3TO5(YDMP)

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
!        O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument

USE YOMMP    , ONLY : TMP
USE PARKIND1 , ONLY : JPRB
USE YOMHOOK  , ONLY : LHOOK,   DR_HOOK
USE YOMDIMF  , ONLY : YRDIMF
USE YOMSP    , ONLY : SPA3
USE YOMSP5   , ONLY : SPA5
USE YOMCT0   , ONLY : LELAM
USE YOM_YGFL , ONLY : YGFL
USE SPECTRAL_FIELDS_MOD, ONLY : SPECTRAL_FIELD, ASSIGNMENT(=)

IMPLICIT NONE

TYPE(TMP)  , INTENT(INOUT) :: YDMP
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!     ------------------------------------------------------------------

!*    1.    ADD SP5Ax to SPAx.
!           ------------------

IF (LHOOK) CALL DR_HOOK('ADD3TO5',0,ZHOOK_HANDLE)
ASSOCIATE(NUMSPFLDS=>YGFL%NUMSPFLDS, &
 & NFD2D=>YRDIMF%NFD2D, &
 & NPSP=>YDMP%NPSP)
SPA5%VOR(:,:) = SPA3%VOR(:,:) + SPA5%VOR(:,:)
SPA5%DIV(:,:) = SPA3%DIV(:,:) + SPA5%DIV(:,:)
SPA5%T(:,:)   = SPA3%T(:,:)   + SPA5%T(:,:)
IF (NUMSPFLDS>0) THEN
  SPA5%GFL(:,:,:)   = SPA3%GFL(:,:,:)   + SPA5%GFL(:,:,:)
ENDIF

IF(NPSP == 1) THEN
  SPA5%SP2D(:,1:NFD2D) = SPA3%SP2D(:,1:NFD2D) + SPA5%SP2D(:,1:NFD2D)
ENDIF

IF (LELAM) SPA5%SP1D(:,:) = SPA3%SP1D(:,:) + SPA5%SP1D(:,:)

!     ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('ADD3TO5',1,ZHOOK_HANDLE)
END SUBROUTINE ADD3TO5
