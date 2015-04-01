!OCL NOEVAL
SUBROUTINE TRANSINV_NHCONVPRHS(&
 ! ----- OUTPUT --------------------------------------------------------------
 & PT,PSPD,PSP,PQ,PL,PI,PR,PS,PG)

!* TRANSINV_NHCONVPRHS
!  - Conversion of NH variables (model to file and vice-versa)
!    Inverse transforms
!    Part of the conversion relevant if LRWSDLR=T, to convert quantities
!    based on "prehyd" towards quantities based on "presim" (or the reverse
!    one).


! Purpose
! -------

! Interface
! ---------
!  * OUTPUT:
!     PT     : temperature
!     PSPD   : NH pressure departure variable "spd"
!     PSP    : log(prehyd)
!     PQ     : moisture
!     PL     : liquid water
!     PI     : ice
!     PR     : rain
!     PS     : snow
!     PG     : graupels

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

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIMV  , ONLY : YRDIMV
USE YOMGEM   , ONLY : YRGEM
USE YOMSP    , ONLY : SPA3
USE YOM_YGFL , ONLY : YGFL
USE SPECTRAL_FIELDS_MOD, ONLY : SPECTRAL_FIELD, ASSIGNMENT(=)

!------------------------------------------------------------------------------

IMPLICIT NONE

REAL(KIND=JPRB),INTENT(OUT) :: PT   (YRGEM%NGPTOT,YRDIMV%NFLEVG)
REAL(KIND=JPRB),INTENT(OUT) :: PSPD (YRGEM%NGPTOT,YRDIMV%NFLEVG)
REAL(KIND=JPRB),INTENT(OUT) :: PSP  (YRGEM%NGPTOT)
REAL(KIND=JPRB),INTENT(OUT) :: PQ   (YRGEM%NGPTOT,YRDIMV%NFLEVG)
REAL(KIND=JPRB),INTENT(OUT) :: PL   (YRGEM%NGPTOT,YRDIMV%NFLEVG)
REAL(KIND=JPRB),INTENT(OUT) :: PI   (YRGEM%NGPTOT,YRDIMV%NFLEVG)
REAL(KIND=JPRB),INTENT(OUT) :: PR   (YRGEM%NGPTOT,YRDIMV%NFLEVG)
REAL(KIND=JPRB),INTENT(OUT) :: PS   (YRGEM%NGPTOT,YRDIMV%NFLEVG)
REAL(KIND=JPRB),INTENT(OUT) :: PG   (YRGEM%NGPTOT,YRDIMV%NFLEVG)

!------------------------------------------------------------------------------

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!------------------------------------------------------------------------------

#include "speree.intfb.h"

!------------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('TRANSINV_NHCONVPRHS',0,ZHOOK_HANDLE)
ASSOCIATE(YI=>YGFL%YI, YL=>YGFL%YL, YQ=>YGFL%YQ, &
 & NFLEVG=>YRDIMV%NFLEVG, NFLSUR=>YRDIMV%NFLSUR, &
 & NGPTOT=>YRGEM%NGPTOT)

!------------------------------------------------------------------------------

!* 1. TRANSFORM SPECTRAL FIELDS TO GRID POINT SPACE
!     ---------------------------------------------

!  1.1 GMV variables

! * temperature
CALL SPEREE(NFLSUR,NFLEVG,SPA3%T,PT)

! * NH pressure departure variable
CALL SPEREE(NFLSUR,NFLEVG,SPA3%SPD,PSPD)

!  1.2 GMVS variables

! * surface pressure
CALL SPEREE(1,1,SPA3%SP,PSP)

!  1.3 GFL variables

! remark: this part has to be rewritten in the future with
!  "global treatment of GFL".

! * specific humidity
IF (YQ%LSP) THEN
  CALL SPEREE(NFLSUR,NFLEVG,SPA3%Q,PQ)
ELSE
  PQ (1:NGPTOT,1:NFLEVG)=0.0_JPRB
ENDIF

! * specific mass of liquid
IF (YL%LSP) THEN
  CALL SPEREE(NFLSUR,NFLEVG,SPA3%L,PL)
ELSE
  PL (1:NGPTOT,1:NFLEVG)=0.0_JPRB
ENDIF

! * specific mass of ice
IF (YI%LSP) THEN
  CALL SPEREE(NFLSUR,NFLEVG,SPA3%I,PI)
ELSE
  PI (1:NGPTOT,1:NFLEVG)=0.0_JPRB
ENDIF

! * Rain, graupel and snow for AROME
PR(1:NGPTOT,1:NFLEVG) =0.0_JPRB
PS(1:NGPTOT,1:NFLEVG) =0.0_JPRB
PG(1:NGPTOT,1:NFLEVG) =0.0_JPRB

!------------------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('TRANSINV_NHCONVPRHS',1,ZHOOK_HANDLE)

END SUBROUTINE TRANSINV_NHCONVPRHS

