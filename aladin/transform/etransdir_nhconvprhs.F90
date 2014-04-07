!OCL NOEVAL
SUBROUTINE ETRANSDIR_NHCONVPRHS(PSPD,PSP)

!* ETRANSDIR_NHCONVPRHS
!  - Conversion of NH variables (model to file and vice-versa)
!    Direct spectral transforms (ALADIN)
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
! End Modifications
!------------------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMHOOK  , ONLY : LHOOK    ,DR_HOOK
USE YOMDIMV  , ONLY : YRDIMV
USE YOMGEM   , ONLY : YRGEM
USE YOMSP    , ONLY : SPSPD    ,SPSP

!------------------------------------------------------------------------------

IMPLICIT NONE

REAL(KIND=JPRB),INTENT(IN) :: PSPD(YRGEM%NGPTOT,YRDIMV%NFLEVG)
REAL(KIND=JPRB),INTENT(IN) :: PSP(YRGEM%NGPTOT)

!------------------------------------------------------------------------------

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!------------------------------------------------------------------------------

#include "ereespe.intfb.h"

!------------------------------------------------------------------------------
ASSOCIATE( NFLSUR=>YRDIMV%NFLSUR, NFLEVG=>YRDIMV%NFLEVG, NGPTOT=>YRGEM%NGPTOT )
IF (LHOOK) CALL DR_HOOK('ETRANSDIR_NHCONVPRHS',0,ZHOOK_HANDLE)

!------------------------------------------------------------------------------

!* 1. TRANSFORM NH FIELDS BACK TO SPECTRAL SPACE
!     ------------------------------------------

! * pressure departure variable
CALL EREESPE(NFLSUR,NFLEVG,SPSPD,PSPD)

! * surface pressure
CALL EREESPE(1,1,SPSP,PSP)

!------------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ETRANSDIR_NHCONVPRHS',1,ZHOOK_HANDLE)
END ASSOCIATE
END SUBROUTINE ETRANSDIR_NHCONVPRHS
