SUBROUTINE SUSPE0(YDGEOMETRY)

!**** *SUSPE0*  - Initialize the spectral fields to 0.

!     Purpose.
!     --------
!           Initialize spectral fields to 0.

!**   Interface.
!     ----------
!        *CALL* *SUSPE0*

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        The spectral fields of the model.

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      Mats Hamrud and Philippe Courtier  *ECMWF*
!      Original : 87-12-14

!     Modifications.
!     --------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      M.Hamrud      01-Dec-2003 CY28R1 Cleaning
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!      -------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIMF  , ONLY : YRDIMF
USE YOMSP    , ONLY : SPA3
USE YOMCT0   , ONLY : LRETCFOU
USE SPECTRAL_FIELDS_MOD, ONLY : SPECTRAL_FIELD, ASSIGNMENT(=)

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT) :: YDGEOMETRY
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "suspectcfou.intfb.h"
!      -----------------------------------------------------------------

!*       1.    Initialize spectral fields
!              ---------------------------

IF (LHOOK) CALL DR_HOOK('SUSPE0',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NFD2D=>YRDIMF%NFD2D, &
 & NPSP=>YDMP%NPSP)
SPA3%SP3D(:,:,:)=0.0_JPRB

IF(NPSP == 1)THEN
  SPA3%SP2D(:,1:NFD2D)=0.0_JPRB
ENDIF

!*       2.  Initialize transmission coefficients for simlpified
!            radiation scheme

! * storage in Fourier coefficients.
IF (LRETCFOU) THEN
  CALL SUSPECTCFOU(YDGEOMETRY)
ENDIF

!      -----------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUSPE0',1,ZHOOK_HANDLE)
END SUBROUTINE SUSPE0
