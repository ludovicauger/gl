!OCL NOEVAL
SUBROUTINE TRANSDIR_NHCONVPRHS(YDGEOMETRY,PSPD,PSP,YDSP)

!* TRANSDIR_NHCONVPRHS
!  - Conversion of NH variables (model to file and vice-versa)
!    Direct spectral transforms.
!    Part of the conversion relevant if LRWSDLR=T, to convert quantities
!    based on "prehyd" towards quantities based on "presim" (or the reverse
!    one).

! Purpose
! -------

! Interface
! ---------
!  * INPUT: 
!    PSPD            : NH pressure departure variable
!    PSP             : log(prehyds)
!
!  * OUTPUT :
!    YDSP            : spectral field in which transformed information is written

! Externals
! ---------

! Method
! ------
!   See documentation

! Reference
! ---------
!        ECMWF Research Department documentation of the IFS
!        ARPEGE documentation (IDEUL)
!        Wood and Staniforth, 2003 (in QJRMS)

! Author
! ------
!   March-2008 K. Yessad (METEO-FRANCE/CNRM/GMAP)

! Modifications
! -------------
!   O. Marsden Aug 2016 : Removed use of SPA3, replaced by explicit spectral argument
! End Modifications
!------------------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE SPECTRAL_FIELDS_MOD, ONLY : SPECTRAL_FIELD, ASSIGNMENT(=)

!------------------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)      ,INTENT(IN)    :: YDGEOMETRY
REAL(KIND=JPRB)     ,INTENT(IN)    :: PSPD(YDGEOMETRY%YRGEM%NGPTOT,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB)     ,INTENT(IN)    :: PSP(YDGEOMETRY%YRGEM%NGPTOT)
TYPE(SPECTRAL_FIELD),INTENT(INOUT) :: YDSP

!------------------------------------------------------------------------------

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!------------------------------------------------------------------------------

#include "reespe.intfb.h"

!------------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('TRANSDIR_NHCONVPRHS',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NFLEVG=>YDDIMV%NFLEVG, NFLSUR=>YDDIMV%NFLSUR, &
 & NGPTOT=>YDGEM%NGPTOT)

!------------------------------------------------------------------------------

!* 1. TRANSFORM NH FIELDS BACK TO SPECTRAL SPACE
!     ------------------------------------------

! * pressure departure variable
CALL REESPE(YDGEOMETRY,NFLSUR,NFLEVG,YDSP%SPD,PSPD)

! * surface pressure 
CALL REESPE(YDGEOMETRY,1,1,YDSP%SP,PSP)

!------------------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('TRANSDIR_NHCONVPRHS',1,ZHOOK_HANDLE)

END SUBROUTINE TRANSDIR_NHCONVPRHS

