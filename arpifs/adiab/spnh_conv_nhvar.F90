SUBROUTINE SPNH_CONV_NHVAR(YDGEOMETRY,LDMODEL_TO_FILE,YDSP)

!* SPNH_CONV_NHVAR - Conversion of NH variables (model to file and vice-versa)

! Purpose
! -------
!   Converts NH pressure departure and pseudovertical divergence
!   between model and file. Variables are scaled in model,
!   unscaled in file. Modifies spectral buffers:
!     SPSPD
!     SPSVD
!     SPNHX (only for d4 + file ---> model conversion)

! Interface
! ---------
!   LDMODEL_TO_FILE - switch for model to file / file to model conversion

! Externals
! ---------

! Method
! ------
!   See documentation

! Reference
! ---------

! Author
! ------
!   25-Jun-2001 P. Smolikova, J. Masek

! Modifications
! -------------
!   31-Mar-2002 P. Smolikova  option NVDVAR=4
!   31-Jan-2003 P. Smolikova  cleaning, bf in GNHX calls
!   19-Sep-2003 G. Hello      cleaning and use of pointers
!   01-Oct-2003 M. Hamrud     CY28 Cleaning
!   23-Mar-2004 G. Hello      Bug correction in file to model part
!   03-Jun-2004 J. Masek      NH cleaning (NPDVAR, NVDVAR)
!   25-Nov-2004 Y. Seity      new arguments to GNHX for R and CP calc.
!   27-Jan-2005 K. Yessad     GNHPDVDCONV-> SPNH_CONV_NHVAR + modularisation
!   N. Wedi and K. Yessad (Jan 2008): different dev for NH model and PC scheme
! End Modifications
!------------------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCT0   , ONLY : LNHDYN, LELAM
USE YOMDIMF  , ONLY : YRDIMF
USE YOMDYNA  , ONLY : NVDVAR, LNH_PDVD, LNH_GEOGW
USE YOMLUN   , ONLY : NULOUT
USE YOM_YGFL , ONLY : YGFL
USE SPECTRAL_FIELDS_DATA, ONLY: SPECTRAL_FIELD

!------------------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY),INTENT(IN)    :: YDGEOMETRY
LOGICAL,INTENT(IN)    :: LDMODEL_TO_FILE 
TYPE(SPECTRAL_FIELD), INTENT(INOUT) :: YDSP

!------------------------------------------------------------------------------

REAL(KIND=JPRB) :: ZU     (YDGEOMETRY%YRGEM%NGPTOT,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZV     (YDGEOMETRY%YRGEM%NGPTOT,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZT     (YDGEOMETRY%YRGEM%NGPTOT,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZTL    (YDGEOMETRY%YRGEM%NGPTOT,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZTM    (YDGEOMETRY%YRGEM%NGPTOT,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZPD    (YDGEOMETRY%YRGEM%NGPTOT,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZPDL   (YDGEOMETRY%YRGEM%NGPTOT,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZPDM   (YDGEOMETRY%YRGEM%NGPTOT,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZVD    (YDGEOMETRY%YRGEM%NGPTOT,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZNHX   (YDGEOMETRY%YRGEM%NGPTOT,YDGEOMETRY%YRDIMV%NFLEVG)

REAL(KIND=JPRB) :: ZSP    (YDGEOMETRY%YRGEM%NGPTOT)
REAL(KIND=JPRB) :: ZSPL   (YDGEOMETRY%YRGEM%NGPTOT)
REAL(KIND=JPRB) :: ZSPM   (YDGEOMETRY%YRGEM%NGPTOT)

REAL(KIND=JPRB) :: ZQ     (YDGEOMETRY%YRGEM%NGPTOT,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZQL    (YDGEOMETRY%YRGEM%NGPTOT,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZQM    (YDGEOMETRY%YRGEM%NGPTOT,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZL     (YDGEOMETRY%YRGEM%NGPTOT,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZLL    (YDGEOMETRY%YRGEM%NGPTOT,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZLM    (YDGEOMETRY%YRGEM%NGPTOT,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZI     (YDGEOMETRY%YRGEM%NGPTOT,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZIL    (YDGEOMETRY%YRGEM%NGPTOT,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZIM    (YDGEOMETRY%YRGEM%NGPTOT,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZR     (YDGEOMETRY%YRGEM%NGPTOT,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZS     (YDGEOMETRY%YRGEM%NGPTOT,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZG     (YDGEOMETRY%YRGEM%NGPTOT,YDGEOMETRY%YRDIMV%NFLEVG)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!------------------------------------------------------------------------------

#include "abor1.intfb.h"
#include "etransdir_nhconv.intfb.h"
#include "etransinv_nhconv.intfb.h"
#include "gnh_conv_nhvar.intfb.h"
#include "gnh_conv_nhvar_geogw.intfb.h"
#include "transdir_nhconv.intfb.h"
#include "transinv_nhconv.intfb.h"

!------------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SPNH_CONV_NHVAR',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(YI=>YGFL%YI, YL=>YGFL%YL, YQ=>YGFL%YQ, &
 & LSPT=>YRDIMF%LSPT, &
 & NFLEVG=>YDDIMV%NFLEVG, &
 & NGPTOT=>YDGEM%NGPTOT)

!------------------------------------------------------------------------------

!* 1. CHECK CONSISTENCY
!     -----------------

IF ( .NOT.LNHDYN ) THEN
  WRITE(NULOUT,*) 'LNHDYN=.F. => SPNH_CONV_NHVAR SHOULD NOT BE CALLED!'
  CALL ABOR1('SPNH_CONV_NHVAR: ABOR1 CALLED!')
ELSEIF ( .NOT.LSPT ) THEN
  WRITE(NULOUT,*) 'LSPT=.F. => CANNOT TRANSFORM NH VARIABLES!'
  CALL ABOR1('SPNH_CONV_NHVAR: ABOR1 CALLED!')
ELSEIF ( (YQ%LGP.OR.YL%LGP.OR.YI%LGP) .AND. NVDVAR == 4 ) THEN
!  WRITE(NULOUT,*) &
!   & 'CANNOT TRANSFORM NH VARIABLES (GP specific humidity and NVDVAR=4)'  
!  CALL ABOR1('SPNH_CONV_NHVAR: ABOR1 CALLED!')
ENDIF

!------------------------------------------------------------------------------

!* 2. TRANSFORM SPECTRAL FIELDS TO GRID POINT SPACE
!     ---------------------------------------------

IF (LELAM) THEN
  CALL ETRANSINV_NHCONV(&
   & YDGEOMETRY,ZU,ZV,ZT,ZTL,ZTM,ZPD,ZPDL,ZPDM,ZVD,ZSP,ZSPL,ZSPM,&
   & ZQ,ZQL,ZQM,ZL,ZLL,ZLM,ZI,ZIL,ZIM,ZR,ZS,ZG,YDSP&
   &)
ELSE
  CALL TRANSINV_NHCONV(&
   & YDGEOMETRY,ZU,ZV,ZT,ZTL,ZTM,ZPD,ZPDL,ZPDM,ZVD,ZSP,ZSPL,ZSPM,&
   & ZQ,ZQL,ZQM,ZL,ZLL,ZLM,ZI,ZIL,ZIM,ZR,ZS,ZG,YDSP&
   &)
ENDIF

!------------------------------------------------------------------------------

!* 3. GRID POINT COMPUTATIONS
!     -----------------------

IF (LNH_PDVD) THEN
  CALL GNH_CONV_NHVAR(YDGEOMETRY,LDMODEL_TO_FILE,&
   & ZU,ZV,ZT,ZTL,ZTM,ZPD,ZPDL,ZPDM,ZVD,ZSP,ZSPL,ZSPM,&
   & ZQ,ZQL,ZQM,ZL,ZLL,ZLM,ZI,ZIL,ZIM,ZR,ZS,ZG,ZNHX)
ELSEIF (LNH_GEOGW) THEN
  CALL GNH_CONV_NHVAR_GEOGW(YDGEOMETRY,LDMODEL_TO_FILE,&
   & ZU,ZV,ZT,ZTL,ZTM,ZPD,ZVD,ZSP,ZQ,ZQL,ZQM,ZL,ZI,ZR,ZS,ZG)
ENDIF

!------------------------------------------------------------------------------

!* 4. TRANSFORM NH FIELDS BACK TO SPECTRAL SPACE
!     ------------------------------------------

IF (LELAM) THEN
  CALL ETRANSDIR_NHCONV(YDGEOMETRY,LDMODEL_TO_FILE,ZPD,ZVD,ZNHX,YDSP)
ELSE
  CALL TRANSDIR_NHCONV(YDGEOMETRY,LDMODEL_TO_FILE,ZPD,ZVD,ZNHX)
ENDIF

!------------------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SPNH_CONV_NHVAR',1,ZHOOK_HANDLE)

END SUBROUTINE SPNH_CONV_NHVAR

