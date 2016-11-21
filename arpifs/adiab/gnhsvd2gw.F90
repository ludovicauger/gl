SUBROUTINE GNHSVD2GW(&
 ! ----- INPUT ---------------------------------------------------------------
 & YDGEOMETRY, KST,KEND,KVDVAR,PSP,PT,PSPD,POROGL,POROGM,PUS,PVS,PNHX,PSVD,&
 ! ----- OUTPUT --------------------------------------------------------------
 & PGW&
 & )

! GNHSVD2GW - Conversion svd ---> gw

! Purpose
! -------
!   Convert vertical divergence variable svd to "g times vertical velocity w".

! Interface
! ---------
!   KST    - start of work
!   KEND   - end of work
!   KVDVAR - controls the prognostic variable for "svd" equation.
!   PSP    - ln(prehyds)
!   PT     - temperature at full levels
!   PSPD   - NH pressure departure variable at full levels
!   POROGL - zonal comp of grad[Phi_surf]
!   POROGM - merid comp of grad[Phi_surf]
!   PUS    - surface U wind
!   PVS    - surface V wind
!   PNHX   - X-term (used only for d4) at full levels
!   PSVD   - vertical divergence variable svd (d3 or d4) at full levels
!   PGW    - g times vertical velocity w

! Externals
! ---------

! Method
! ------

! Reference
! ---------

! Author
! ------
!   J. Masek (SHMI)

! Modifications
! -------------
!   01-Oct-2003 M. Hamrud  CY28 Cleaning
!   03-Jun-2004 J. Masek   NH cleaning (NPDVAR, NVDVAR)
!   25-Jan-2005 K. Yessad  Cleanings, more modularisation.
!   N. Wedi and K. Yessad (Jan 2008): different dev for NH model and PC scheme
!   K. Yessad (Dec 2011): Use GPHPRE.
!------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDYNA  , ONLY : LNH_GEOGW, LRWSDLR
USE YOMCVER  , ONLY : LVERTFE, LVFE_GW
USE INTDYN_MOD,ONLY : YYTXYB

! -----------------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)    ,INTENT(IN)    :: YDGEOMETRY
INTEGER(KIND=JPIM),INTENT(IN)    :: KST 
INTEGER(KIND=JPIM),INTENT(IN)    :: KEND 
INTEGER(KIND=JPIM),INTENT(IN)    :: KVDVAR
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSP   (YDGEOMETRY%YRDIM%NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PT    (YDGEOMETRY%YRDIM%NPROMA,   YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPD  (YDGEOMETRY%YRDIM%NPROMA,   YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGL(YDGEOMETRY%YRDIM%NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGM(YDGEOMETRY%YRDIM%NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUS   (YDGEOMETRY%YRDIM%NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVS   (YDGEOMETRY%YRDIM%NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PNHX  (YDGEOMETRY%YRDIM%NPROMA,   YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSVD  (YDGEOMETRY%YRDIM%NPROMA,   YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGW   (YDGEOMETRY%YRDIM%NPROMA, 0:YDGEOMETRY%YRDIMV%NFLEVG) 

! -----------------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JROF

REAL(KIND=JPRB) :: ZHOOK_HANDLE

REAL(KIND=JPRB) :: ZXYB  (YDGEOMETRY%YRDIM%NPROMA,   YDGEOMETRY%YRDIMV%NFLEVG,YYTXYB%NDIM)
REAL(KIND=JPRB) :: ZPREF (YDGEOMETRY%YRDIM%NPROMA,   YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZNHPREF(YDGEOMETRY%YRDIM%NPROMA,  YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZNHPPI(YDGEOMETRY%YRDIM%NPROMA,   YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZRNHPPI(YDGEOMETRY%YRDIM%NPROMA,  YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZPDEP (YDGEOMETRY%YRDIM%NPROMA,   YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZGWF  (YDGEOMETRY%YRDIM%NPROMA,   YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZGWH  (YDGEOMETRY%YRDIM%NPROMA, 0:YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZPREH (YDGEOMETRY%YRDIM%NPROMA, 0:YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZDVER (YDGEOMETRY%YRDIM%NPROMA,   YDGEOMETRY%YRDIMV%NFLEVG) 

! -----------------------------------------------------------------------------

#include "abor1.intfb.h"
#include "gnhpre.intfb.h"
#include "gphpre.intfb.h"
#include "gpgw.intfb.h"

! -----------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GNHSVD2GW',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP,  &
 & YDSPGEOM=>YDGEOMETRY%YSPGEOM, YDCSGEOM=>YDGEOMETRY%YRCSGEOM, YDCSGEOM_NB=>YDGEOMETRY%YRCSGEOM_NB,  &
 & YDGSGEOM=>YDGEOMETRY%YRGSGEOM, YDGSGEOM_NB=>YDGEOMETRY%YRGSGEOM_NB, YDHSLMER=>YDGEOMETRY%YRHSLMER,  &
 & YDLAP=>YDGEOMETRY%YRLAP, YDCSGLEG=>YDGEOMETRY%YRCSGLEG, YDSTA=>YDGEOMETRY%YRSTA, YDSTADLR=>YDGEOMETRY%YRSTADLR,  &
 & YDVAB=>YDGEOMETRY%YRVAB, &
  & YDVETA=>YDGEOMETRY%YRVETA, YDVFE=>YDGEOMETRY%YRVFE, YDVSLETA=>YDGEOMETRY%YRVSLETA, YDVSPLIP=>YDGEOMETRY%YRVSPLIP)
ASSOCIATE(NPROMA=>YDDIM%NPROMA, &
 & NFLEVG=>YDDIMV%NFLEVG)

! -----------------------------------------------------------------------------

IF (LNH_GEOGW) THEN
  CALL ABOR1('GNHSVD2GW: should not be called for Phi-gw NH model')
ENDIF
IF (LRWSDLR) THEN
  CALL ABOR1('GNHSVD2GW: LRWSDLR not yet coded')
ENDIF

! convert ln(prehyds) to prehyds
DO JROF = KST, KEND
  ZPREH(JROF, NFLEVG) = EXP(PSP(JROF))
ENDDO

! compute half and full level pressures "pre"
CALL GPHPRE(NPROMA,NFLEVG,KST,KEND,YDVAB,ZPREH,PXYB=ZXYB,PRESF=ZPREF)

! transform NH pressure departure to (pre-prehyd)
CALL GNHPRE(YDGEOMETRY,NPROMA,NFLEVG,KST,KEND,PSPD,ZPREF,ZNHPREF,ZNHPPI,ZRNHPPI,ZPDEP)

! transform "svd" into "dver"
IF (KVDVAR == 3) THEN
  ZDVER(KST:KEND,1:NFLEVG)=PSVD(KST:KEND,1:NFLEVG)
ELSEIF (KVDVAR == 4) THEN
  ZDVER(KST:KEND,1:NFLEVG)=PSVD(KST:KEND,1:NFLEVG)-PNHX(KST:KEND,1:NFLEVG)
ENDIF

! transform "dver" into "gw"
CALL GPGW(&
 & YDGEOMETRY,NFLEVG,NPROMA,KST,KEND,.FALSE.,.FALSE.,&
 & POROGL,POROGM,ZXYB(:,:,YYTXYB%M_LNPR),ZXYB(:,:,YYTXYB%M_ALPH),PUS,PVS,&
 & PT,ZDVER,ZRNHPPI,&
 & ZGWH,ZGWF&
 & )

! save full level or half level "gw" according to "lvertfe"
IF (LVERTFE.AND.LVFE_GW) THEN
  PGW(KST:KEND,1:NFLEVG)=ZGWF(KST:KEND,1:NFLEVG)
ELSE
  PGW(KST:KEND,0:NFLEVG)=ZGWH(KST:KEND,0:NFLEVG)
ENDIF

! -----------------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('GNHSVD2GW',1,ZHOOK_HANDLE)

END SUBROUTINE GNHSVD2GW

