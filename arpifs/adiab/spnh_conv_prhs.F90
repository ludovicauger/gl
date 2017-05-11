SUBROUTINE SPNH_CONV_PRHS(YDGEOMETRY,YDML_GCONF,LDMODEL_TO_FILE,YDSP)

!* SPNH_CONV_PRHS
!  - Conversion of NH variables (model to file and vice-versa).
!    Part of the conversion relevant if LRWSDLR=T, to convert quantities
!    based on "prehyd" towards quantities based on "presim" (or the reverse
!    one).

! Purpose
! -------
!   Converts:
!    log(prehyds) <-> log(presims)
!    pre-prehyd <-> pre-presim  
!   Conversion also acts on derivatives, but it does not appear in this routine.

! Interface
! ---------
!   YDGEOMETRY      - self-explanatory, right?
!   LDMODEL_TO_FILE - switch for model to file / file to model conversion
!   YDSP            - spectral_field argument replacing previous use of SPA3 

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
!   K. Yessad (July 2014): Move some variables.
!   O. Marsden August 2016 : Added explicit spectral argument, to replace use of SPA3 in routines called
! End Modifications
!------------------------------------------------------------------------------

USE MODEL_GENERAL_CONF_MOD , ONLY : MODEL_GENERAL_CONF_TYPE
USE GEOMETRY_MOD           , ONLY : GEOMETRY
USE PARKIND1               , ONLY : JPIM, JPRB
USE YOMHOOK                , ONLY : LHOOK, DR_HOOK
USE YOMMP0                 , ONLY : NPRINTLEV
USE YOMCT0                 , ONLY : LELAM
USE YOMDYNA                , ONLY : LRWSDLR 
USE YOMLUN                 , ONLY : NULOUT
USE SPECTRAL_FIELDS_MOD    , ONLY : SPECTRAL_FIELD

!------------------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)               ,INTENT(IN)    :: YDGEOMETRY
TYPE(MODEL_GENERAL_CONF_TYPE),INTENT(IN)    :: YDML_GCONF
LOGICAL                      ,INTENT(IN)    :: LDMODEL_TO_FILE 
TYPE(SPECTRAL_FIELD)         ,INTENT(INOUT) :: YDSP

!------------------------------------------------------------------------------

REAL(KIND=JPRB) :: ZT     (YDGEOMETRY%YRGEM%NGPTOT,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZPD    (YDGEOMETRY%YRGEM%NGPTOT,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZSP    (YDGEOMETRY%YRGEM%NGPTOT)
REAL(KIND=JPRB) :: ZQ     (YDGEOMETRY%YRGEM%NGPTOT,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZL     (YDGEOMETRY%YRGEM%NGPTOT,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZI     (YDGEOMETRY%YRGEM%NGPTOT,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZR     (YDGEOMETRY%YRGEM%NGPTOT,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZS     (YDGEOMETRY%YRGEM%NGPTOT,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZG     (YDGEOMETRY%YRGEM%NGPTOT,YDGEOMETRY%YRDIMV%NFLEVG)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!------------------------------------------------------------------------------

#include "abor1.intfb.h"
#include "etransdir_nhconvprhs.intfb.h"
#include "etransinv_nhconvprhs.intfb.h"
#include "gnh_conv_prhs.intfb.h"
#include "transdir_nhconvprhs.intfb.h"
#include "transinv_nhconvprhs.intfb.h"

!------------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SPNH_CONV_PRHS',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM, &
  & YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP, YDDIMF=>YDML_GCONF%YRDIMF)
ASSOCIATE(LSPT=>YDDIMF%LSPT, &
 & NFLEVG=>YDDIMV%NFLEVG, &
 & NGPTOT=>YDGEM%NGPTOT)
!------------------------------------------------------------------------------

!* 1. CHECK CONSISTENCY
!     -----------------

IF (NPRINTLEV>=1) THEN
  IF (LDMODEL_TO_FILE) THEN
    WRITE(NULOUT,*)
    WRITE(NULOUT,*) ' ENTER SPNH_CONV_PRHS MODEL TO FILE'
  ELSE
    WRITE(NULOUT,*)
    WRITE(NULOUT,*) ' ENTER SPNH_CONV_PRHS FILE TO MODEL'
  ENDIF
ENDIF

IF ( .NOT.LRWSDLR ) THEN
  WRITE(NULOUT,*) 'LRWSDLR=.F. => SPNH_CONV_PRHS SHOULD NOT BE CALLED!'
  CALL ABOR1('SPNH_CONV_PRHS: ABOR1 CALLED!')
ELSEIF ( .NOT.LSPT ) THEN
  WRITE(NULOUT,*) 'LSPT=.F. => CANNOT TRANSFORM NH VARIABLES!'
  CALL ABOR1('SPNH_CONV_PRHS: ABOR1 CALLED!')
ENDIF

!------------------------------------------------------------------------------

!* 2. TRANSFORM SPECTRAL FIELDS TO GRID POINT SPACE
!     ---------------------------------------------

IF (LELAM) THEN
  CALL ETRANSINV_NHCONVPRHS(YDGEOMETRY,YDML_GCONF%YGFL,YDSP,ZT,ZPD,ZSP,ZQ,ZL,ZI,ZR,ZS,ZG)
ELSE
  CALL TRANSINV_NHCONVPRHS(YDGEOMETRY,YDML_GCONF%YGFL,YDSP,ZT,ZPD,ZSP,ZQ,ZL,ZI,ZR,ZS,ZG)
ENDIF

!------------------------------------------------------------------------------

!* 3. GRID POINT COMPUTATIONS
!     -----------------------

CALL GNH_CONV_PRHS(YDGEOMETRY,LDMODEL_TO_FILE,ZT,ZQ,ZL,ZI,ZR,ZS,ZG,ZPD,ZSP)

!------------------------------------------------------------------------------

!* 4. TRANSFORM NH FIELDS BACK TO SPECTRAL SPACE
!     ------------------------------------------

IF (LELAM) THEN
  CALL ETRANSDIR_NHCONVPRHS(YDGEOMETRY,ZPD,ZSP,YDSP)
ELSE
  CALL TRANSDIR_NHCONVPRHS(YDGEOMETRY,ZPD,ZSP,YDSP)
ENDIF

!------------------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SPNH_CONV_PRHS',1,ZHOOK_HANDLE)
END SUBROUTINE SPNH_CONV_PRHS

