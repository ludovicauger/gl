SUBROUTINE SUSPE0(YDGEOMETRY, YDSPEC)

!**** *SUSPE0*  - Initialize the spectral fields to 0.

!     Purpose.
!     --------
!           Initialize spectral fields to 0.

!**   Interface.
!     ----------
!        *CALL* *SUSPE0*

!        Explicit arguments :
!        --------------------
!        YDGEOMETRY
!        YDSPEC  (replaces the previously implicit argument SPA3)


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
!      O.Marsden     August 2016 Work on explicit spectral field argument
!      -------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIMF  , ONLY : YRDIMF
USE YOMCT0   , ONLY : LRETCFOU
USE SPECTRAL_FIELDS_MOD, ONLY : SPECTRAL_FIELD, ASSIGNMENT(=)

IMPLICIT NONE

TYPE(GEOMETRY)      , INTENT(IN)    :: YDGEOMETRY
TYPE(SPECTRAL_FIELD), INTENT(INOUT) :: YDSPEC
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "suspectcfou.intfb.h"
!      -----------------------------------------------------------------

!*       1.    Initialize spectral fields
!              ---------------------------

IF (LHOOK) CALL DR_HOOK('SUSPE0',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NFD2D=>YRDIMF%NFD2D, &
 & NPSP=>YDMP%NPSP)
YDSPEC%SP3D(:,:,:)=0.0_JPRB

IF(NPSP == 1)THEN
  YDSPEC%SP2D(:,1:NFD2D)=0.0_JPRB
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
