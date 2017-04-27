!OCL NOEVAL
SUBROUTINE TRANSINV_NHCONVPRHS(YDGEOMETRY,YGFL,YDSP,&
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
!  * INPUT :
!     YDGEOMETRY : self-explanatory
!     YDSP       : spectral information to be transformed 
!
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
!   O. Marsden Aug 2016 : Removed use of SPA3, replaced by explicit spectral argument


! Modifications
! -------------
! End Modifications
!------------------------------------------------------------------------------

USE GEOMETRY_MOD       , ONLY : GEOMETRY
USE PARKIND1           , ONLY : JPIM, JPRB
USE YOMHOOK            , ONLY : LHOOK, DR_HOOK
USE YOM_YGFL           , ONLY : TYPE_GFLD
USE SPECTRAL_FIELDS_MOD, ONLY : SPECTRAL_FIELD, ASSIGNMENT(=)

!------------------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)      ,INTENT(IN)    :: YDGEOMETRY
TYPE(TYPE_GFLD)     ,INTENT(IN)    :: YGFL
TYPE(SPECTRAL_FIELD),INTENT(IN)    :: YDSP
REAL(KIND=JPRB)     ,INTENT(OUT)   :: PT   (YDGEOMETRY%YRGEM%NGPTOT,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB)     ,INTENT(OUT)   :: PSPD (YDGEOMETRY%YRGEM%NGPTOT,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB)     ,INTENT(OUT)   :: PSP  (YDGEOMETRY%YRGEM%NGPTOT)
REAL(KIND=JPRB)     ,INTENT(OUT)   :: PQ   (YDGEOMETRY%YRGEM%NGPTOT,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB)     ,INTENT(OUT)   :: PL   (YDGEOMETRY%YRGEM%NGPTOT,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB)     ,INTENT(OUT)   :: PI   (YDGEOMETRY%YRGEM%NGPTOT,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB)     ,INTENT(OUT)   :: PR   (YDGEOMETRY%YRGEM%NGPTOT,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB)     ,INTENT(OUT)   :: PS   (YDGEOMETRY%YRGEM%NGPTOT,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB)     ,INTENT(OUT)   :: PG   (YDGEOMETRY%YRGEM%NGPTOT,YDGEOMETRY%YRDIMV%NFLEVG)

!------------------------------------------------------------------------------

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!------------------------------------------------------------------------------

#include "speree.intfb.h"

!------------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('TRANSINV_NHCONVPRHS',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(YI=>YGFL%YI, YL=>YGFL%YL, YQ=>YGFL%YQ, &
 & NFLEVG=>YDDIMV%NFLEVG, NFLSUR=>YDDIMV%NFLSUR, &
 & NGPTOT=>YDGEM%NGPTOT)
!------------------------------------------------------------------------------

!* 1. TRANSFORM SPECTRAL FIELDS TO GRID POINT SPACE
!     ---------------------------------------------

!  1.1 GMV variables

! * temperature
CALL SPEREE(YDGEOMETRY,NFLSUR,NFLEVG,YDSP%T,PT)

! * NH pressure departure variable
CALL SPEREE(YDGEOMETRY,NFLSUR,NFLEVG,YDSP%SPD,PSPD)

!  1.2 GMVS variables

! * surface pressure
CALL SPEREE(YDGEOMETRY,1,1,YDSP%SP,PSP)

!  1.3 GFL variables

! remark: this part has to be rewritten in the future with
!  "global treatment of GFL".

! * specific humidity
IF (YQ%LSP) THEN
  CALL SPEREE(YDGEOMETRY,NFLSUR,NFLEVG,YDSP%Q,PQ)
ELSE
  PQ (1:NGPTOT,1:NFLEVG)=0.0_JPRB
ENDIF

! * specific mass of liquid
IF (YL%LSP) THEN
  CALL SPEREE(YDGEOMETRY,NFLSUR,NFLEVG,YDSP%L,PL)
ELSE
  PL (1:NGPTOT,1:NFLEVG)=0.0_JPRB
ENDIF

! * specific mass of ice
IF (YI%LSP) THEN
  CALL SPEREE(YDGEOMETRY,NFLSUR,NFLEVG,YDSP%I,PI)
ELSE
  PI (1:NGPTOT,1:NFLEVG)=0.0_JPRB
ENDIF

! * Rain, graupel and snow for AROME
PR(1:NGPTOT,1:NFLEVG) =0.0_JPRB
PS(1:NGPTOT,1:NFLEVG) =0.0_JPRB
PG(1:NGPTOT,1:NFLEVG) =0.0_JPRB

!------------------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('TRANSINV_NHCONVPRHS',1,ZHOOK_HANDLE)

END SUBROUTINE TRANSINV_NHCONVPRHS

