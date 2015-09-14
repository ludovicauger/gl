!OCL NOEVAL
SUBROUTINE TRANSINV_NHCONV(&
 ! ----- OUTPUT --------------------------------------------------------------
 & YDGEOMETRY,PU,PV,PT,PTL,PTM,PSPD,PSPDL,PSPDM,PSVD,PSP,PSPL,PSPM,&
 & PQ,PQL,PQM,PL,PLL,PLM,PI,PIL,PIM,PR,PS,PG&
 &)

!* TRANSINV_NHCONV - Conversion of NH variables (model to file and vice-versa)
!                    Inverse transforms

! Purpose
! -------

! Interface
! ---------
!  * OUTPUT:
!     PU     : U-wind
!     PV     : V-wind
!     PT     : temperature
!     PTL    : zonal comp of grad(temperature)
!     PTM    : merid comp of grad(temperature)
!     PSPD   : NH pressure departure variable "spd"
!     PSPDL  : zonal comp of grad(spd)
!     PSPDM  : merid comp of grad(spd)
!     PSVD   : NH vertical divergence variable "svd"
!     PSP    : log(prehyd)
!     PSPL   : zonal comp of grad(log(prehyd))
!     PSPM   : merid comp of grad(log(prehyd))
!     PQ     : moisture
!     PQL    : zonal comp of grad(moisture)
!     PQM    : merid comp of grad(moisture)
!     PL     : liquid water
!     PLL    : zonal comp of grad(liquid water)
!     PLM    : merid comp of grad(liquid water)
!     PI     : ice
!     PIL    : zonal comp of grad(ice)
!     PIM    : merid comp of grad(ice)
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

! Author
! ------
!   27-Jan-2005 K. Yessad (after old part 2 of GNHPDVDCONV)

! Modifications
! -------------
!   13-Oct-2005 K. Yessad       : B-level parallelisation.
!   N. Wedi and K. Yessad (Jan 2008): different dev for NH model and PC scheme
!   K. Yessad (Dec 2009): bug corrections
!   K. Yessad (Jan 2011): merge SPEREE and SPEREE_DER.
!   O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
! End Modifications
!------------------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDYNA  , ONLY : NVDVAR, NPDVAR, LNH_PDVD, LNH_GEOGW, LRWSDLR
USE YOMSP    , ONLY : SPA3
USE YOM_YGFL , ONLY : YGFL
USE SPECTRAL_FIELDS_MOD, ONLY : SPECTRAL_FIELD, ASSIGNMENT(=)

!------------------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT) :: YDGEOMETRY
REAL(KIND=JPRB),INTENT(OUT) :: PU   (YDGEOMETRY%YRGEM%NGPTOT,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB),INTENT(OUT) :: PV   (YDGEOMETRY%YRGEM%NGPTOT,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB),INTENT(OUT) :: PT   (YDGEOMETRY%YRGEM%NGPTOT,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB),INTENT(OUT) :: PTL  (YDGEOMETRY%YRGEM%NGPTOT,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB),INTENT(OUT) :: PTM  (YDGEOMETRY%YRGEM%NGPTOT,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB),INTENT(OUT) :: PSPD (YDGEOMETRY%YRGEM%NGPTOT,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB),INTENT(OUT) :: PSPDL(YDGEOMETRY%YRGEM%NGPTOT,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB),INTENT(OUT) :: PSPDM(YDGEOMETRY%YRGEM%NGPTOT,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB),INTENT(OUT) :: PSVD (YDGEOMETRY%YRGEM%NGPTOT,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB),INTENT(OUT) :: PSP  (YDGEOMETRY%YRGEM%NGPTOT)
REAL(KIND=JPRB),INTENT(OUT) :: PSPL (YDGEOMETRY%YRGEM%NGPTOT)
REAL(KIND=JPRB),INTENT(OUT) :: PSPM (YDGEOMETRY%YRGEM%NGPTOT)
REAL(KIND=JPRB),INTENT(OUT) :: PQ   (YDGEOMETRY%YRGEM%NGPTOT,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB),INTENT(OUT) :: PQL  (YDGEOMETRY%YRGEM%NGPTOT,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB),INTENT(OUT) :: PQM  (YDGEOMETRY%YRGEM%NGPTOT,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB),INTENT(OUT) :: PL   (YDGEOMETRY%YRGEM%NGPTOT,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB),INTENT(OUT) :: PLL  (YDGEOMETRY%YRGEM%NGPTOT,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB),INTENT(OUT) :: PLM  (YDGEOMETRY%YRGEM%NGPTOT,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB),INTENT(OUT) :: PI   (YDGEOMETRY%YRGEM%NGPTOT,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB),INTENT(OUT) :: PIL  (YDGEOMETRY%YRGEM%NGPTOT,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB),INTENT(OUT) :: PIM  (YDGEOMETRY%YRGEM%NGPTOT,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB),INTENT(OUT) :: PR   (YDGEOMETRY%YRGEM%NGPTOT,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB),INTENT(OUT) :: PS   (YDGEOMETRY%YRGEM%NGPTOT,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB),INTENT(OUT) :: PG   (YDGEOMETRY%YRGEM%NGPTOT,YDGEOMETRY%YRDIMV%NFLEVG)

!------------------------------------------------------------------------------

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!------------------------------------------------------------------------------

#include "speree.intfb.h"
#include "speuv.intfb.h"

!------------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('TRANSINV_NHCONV',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(YI=>YGFL%YI, YL=>YGFL%YL, YQ=>YGFL%YQ, &
 & NFLEVG=>YDDIMV%NFLEVG, NFLSUR=>YDDIMV%NFLSUR, &
 & NGPTOT=>YDGEM%NGPTOT)

!------------------------------------------------------------------------------

!* 1. TRANSFORM SPECTRAL FIELDS TO GRID POINT SPACE
!     ---------------------------------------------

!  1.1 GMV variables

IF (LNH_PDVD) THEN

  ! * vorticity, divergence, wind
  CALL SPEUV(YDGEOMETRY,SPA3%VOR,SPA3%DIV,PU,PV,NFLSUR,NFLEVG,1)

  ! * temperature
  IF ( NVDVAR == 4 ) THEN
    CALL SPEREE(YDGEOMETRY,NFLSUR,NFLEVG,SPA3%T,PT,PREELL=PTL,PREELM=PTM)
  ELSEIF ( NVDVAR == 3 ) THEN
    CALL SPEREE(YDGEOMETRY,NFLSUR,NFLEVG,SPA3%T,PT)
  ENDIF

  ! * NH pressure departure variable
  IF ( NVDVAR == 4 ) THEN
    CALL SPEREE(YDGEOMETRY,NFLSUR,NFLEVG,SPA3%SPD,PSPD,PREELL=PSPDL,PREELM=PSPDM)
  ELSEIF ( NVDVAR == 3 ) THEN
    CALL SPEREE(YDGEOMETRY,NFLSUR,NFLEVG,SPA3%SPD,PSPD)
  ENDIF

  ! * NH vertical divergence variable
  CALL SPEREE(YDGEOMETRY,NFLSUR,NFLEVG,SPA3%SVD,PSVD)

ELSEIF (LNH_GEOGW) THEN

  ! * vorticity, divergence, wind
  CALL SPEUV(YDGEOMETRY,SPA3%VOR,SPA3%DIV,PU,PV,NFLSUR,NFLEVG,1)

  ! * temperature
  CALL SPEREE(YDGEOMETRY,NFLSUR,NFLEVG,SPA3%T,PT,PREELL=PTL,PREELM=PTM)

  ! * NH pressure departure variable
  CALL SPEREE(YDGEOMETRY,NFLSUR,NFLEVG,SPA3%SPD,PSPD,PREELL=PSPDL,PREELM=PSPDM)

  ! * NH vertical divergence variable
  CALL SPEREE(YDGEOMETRY,NFLSUR,NFLEVG,SPA3%SVD,PSVD)

ENDIF


!  1.2 GMVS variables

! * surface pressure
IF (LNH_PDVD) THEN
  IF ( NPDVAR == 2 ) THEN
    IF ( NVDVAR == 4 ) THEN
      CALL SPEREE(YDGEOMETRY,1,1,SPA3%SP,PSP,PREELL=PSPL,PREELM=PSPM)
    ELSEIF ( NVDVAR == 3 ) THEN
      CALL SPEREE(YDGEOMETRY,1,1,SPA3%SP,PSP)
    ENDIF
  ENDIF
ELSEIF (LNH_GEOGW) THEN
  CALL SPEREE(YDGEOMETRY,1,1,SPA3%SP,PSP,PREELL=PSPL,PREELM=PSPM)
ENDIF


!  1.3 GFL variables

! remark: this part has to be rewritten in the future with
!  "global treatment of GFL".

IF ( (LNH_PDVD.AND.NVDVAR == 4).OR.LNH_GEOGW ) THEN

  ! * specific humidity
  IF (YQ%LSP) THEN
    CALL SPEREE(YDGEOMETRY,NFLSUR,NFLEVG,SPA3%Q,PQ,PREELL=PQL,PREELM=PQM)
  ELSE
    PQ (1:NGPTOT,1:NFLEVG)=0.0_JPRB
    PQM(1:NGPTOT,1:NFLEVG)=0.0_JPRB
    PQL(1:NGPTOT,1:NFLEVG)=0.0_JPRB
  ENDIF

  ! * specific mass of liquid
  IF (YL%LSP) THEN
    CALL SPEREE(YDGEOMETRY,NFLSUR,NFLEVG,SPA3%L,PL,PREELL=PLL,PREELM=PLM)
  ELSE
    PL (1:NGPTOT,1:NFLEVG)=0.0_JPRB
    PLM(1:NGPTOT,1:NFLEVG)=0.0_JPRB
    PLL(1:NGPTOT,1:NFLEVG)=0.0_JPRB
  ENDIF

  ! * specific mass of ice
  IF (YI%LSP) THEN
    CALL SPEREE(YDGEOMETRY,NFLSUR,NFLEVG,SPA3%I,PI,PREELL=PIL,PREELM=PIM)
  ELSE
    PI (1:NGPTOT,1:NFLEVG)=0.0_JPRB
    PIM(1:NGPTOT,1:NFLEVG)=0.0_JPRB
    PIL(1:NGPTOT,1:NFLEVG)=0.0_JPRB
  ENDIF

  ! * Rain, graupel and snow for AROME
  PR(1:NGPTOT,1:NFLEVG) =0.0_JPRB
  PS(1:NGPTOT,1:NFLEVG) =0.0_JPRB
  PG(1:NGPTOT,1:NFLEVG) =0.0_JPRB

ELSEIF (LNH_PDVD.AND.LRWSDLR.AND.NVDVAR == 3) THEN

  ! * specific humidity
  IF (YQ%LSP) THEN
    CALL SPEREE(YDGEOMETRY,NFLSUR,NFLEVG,SPA3%Q,PQ)
  ELSE
    PQ (1:NGPTOT,1:NFLEVG)=0.0_JPRB
  ENDIF

  ! * specific mass of liquid
  IF (YL%LSP) THEN
    CALL SPEREE(YDGEOMETRY,NFLSUR,NFLEVG,SPA3%L,PL)
  ELSE 
    PL (1:NGPTOT,1:NFLEVG)=0.0_JPRB
  ENDIF
  
  ! * specific mass of ice
  IF (YI%LSP) THEN
    CALL SPEREE(YDGEOMETRY,NFLSUR,NFLEVG,SPA3%I,PI)
  ELSE
    PI (1:NGPTOT,1:NFLEVG)=0.0_JPRB
  ENDIF
  
  ! * Rain, graupel and snow for AROME
  PR(1:NGPTOT,1:NFLEVG) =0.0_JPRB
  PS(1:NGPTOT,1:NFLEVG) =0.0_JPRB
  PG(1:NGPTOT,1:NFLEVG) =0.0_JPRB

ENDIF ! NVDVAR

!------------------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('TRANSINV_NHCONV',1,ZHOOK_HANDLE)

END SUBROUTINE TRANSINV_NHCONV

