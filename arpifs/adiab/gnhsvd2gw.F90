SUBROUTINE GNHSVD2GW( &
 ! ----- INPUT ---------------------------------------------------------------
 & KST,KEND,KVDVAR,PSP,PT,PSPD,POROGL,POROGM,PUS,PVS,PNHX,PSVD, &
 ! ----- OUTPUT --------------------------------------------------------------
 & PGW &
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

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIM   , ONLY : YRDIM
USE YOMDIMV  , ONLY : YRDIMV
USE YOMDYNA  , ONLY : LNH_GEOGW, LRWSDLR
USE YOMVERT  , ONLY : YRVAB
USE YOMCVER  , ONLY : LVERTFE, LVFE_GW
USE INTDYN_MOD,ONLY : YYTXYB

! -----------------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KST 
INTEGER(KIND=JPIM),INTENT(IN)    :: KEND 
INTEGER(KIND=JPIM),INTENT(IN)    :: KVDVAR
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSP   (YRDIM%NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PT    (YRDIM%NPROMA,   YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPD  (YRDIM%NPROMA,   YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGL(YRDIM%NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGM(YRDIM%NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUS   (YRDIM%NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVS   (YRDIM%NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PNHX  (YRDIM%NPROMA,   YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSVD  (YRDIM%NPROMA,   YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGW   (YRDIM%NPROMA, 0:YRDIMV%NFLEVG) 

! -----------------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JROF

REAL(KIND=JPRB) :: ZHOOK_HANDLE

REAL(KIND=JPRB) :: ZXYB  (YRDIM%NPROMA,   YRDIMV%NFLEVG,YYTXYB%NDIM)
REAL(KIND=JPRB) :: ZPREF (YRDIM%NPROMA,   YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZNHPREF(YRDIM%NPROMA,  YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZNHPPI(YRDIM%NPROMA,   YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZRNHPPI(YRDIM%NPROMA,  YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZPDEP (YRDIM%NPROMA,   YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZGWF  (YRDIM%NPROMA,   YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZGWH  (YRDIM%NPROMA, 0:YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZPREH (YRDIM%NPROMA, 0:YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZDVER (YRDIM%NPROMA,   YRDIMV%NFLEVG) 

! -----------------------------------------------------------------------------

#include "abor1.intfb.h"
#include "gnhpre.intfb.h"
#include "gphpre.intfb.h"
#include "gpgw.intfb.h"

! -----------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GNHSVD2GW',0,ZHOOK_HANDLE)
ASSOCIATE(NPROMA=>YRDIM%NPROMA, &
 & NFLEVG=>YRDIMV%NFLEVG)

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
CALL GPHPRE(NPROMA,NFLEVG,KST,KEND,YRVAB,ZPREH,PXYB=ZXYB,PRESF=ZPREF)

! transform NH pressure departure to (pre-prehyd)
CALL GNHPRE(NPROMA,NFLEVG,KST,KEND,PSPD,ZPREF,ZNHPREF,ZNHPPI,ZRNHPPI,ZPDEP)

! transform "svd" into "dver"
IF (KVDVAR == 3) THEN
  ZDVER(KST:KEND,1:NFLEVG)=PSVD(KST:KEND,1:NFLEVG)
ELSEIF (KVDVAR == 4) THEN
  ZDVER(KST:KEND,1:NFLEVG)=PSVD(KST:KEND,1:NFLEVG)-PNHX(KST:KEND,1:NFLEVG)
ENDIF

! transform "dver" into "gw"
CALL GPGW( &
 & NFLEVG,NPROMA,KST,KEND,.FALSE.,.FALSE., &
 & POROGL,POROGM,ZXYB(:,:,YYTXYB%M_LNPR),ZXYB(:,:,YYTXYB%M_ALPH),PUS,PVS, &
 & PT,ZDVER,ZRNHPPI, &
 & ZGWH,ZGWF &
 & )

! save full level or half level "gw" according to "lvertfe"
IF (LVERTFE.AND.LVFE_GW) THEN
  PGW(KST:KEND,1:NFLEVG)=ZGWF(KST:KEND,1:NFLEVG)
ELSE
  PGW(KST:KEND,0:NFLEVG)=ZGWH(KST:KEND,0:NFLEVG)
ENDIF

! -----------------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('GNHSVD2GW',1,ZHOOK_HANDLE)

END SUBROUTINE GNHSVD2GW

