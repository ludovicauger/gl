SUBROUTINE GNHDLRA_STA( &
 ! ----- INPUT ---------------------------------------------------------------
 & KPROMA,KST,KEND,LDGEO,POROG,PSP,PT, &
 ! ----- OUTPUT --------------------------------------------------------------
 & PRDLR, &
 ! ----- OPTIONAL INPUT AND OUTPUT -------------------------------------------
 & PIF,PIH)

! -----
! REMARKS:
!  - The structure of this routine must remain consistent with the
!    one of CPG_GP and GNHX.
!  - PSP contains log(presim), where d presim/d prehyd = r**2/a**2.
! -----

! GNHDLRA_STA - Diagnose "r" radius variables like "r/a", "a/r".
!           Hat routine for GNHDLR, computing also the intermediate quantities
!           necessary to compute "r" (like "presim", R, "pre-presim").
!           Version of GNHDLRA designed for standard atmosphere
!           (ignores GFL variables and NH effects).

! Purpose
! -------
!   See above, and also comments in GNHDLR. 

! Interface
! ---------
! * INPUT:
!   KPROMA  - length of work
!   KST     - start of work
!   KEND    - end of work
!   LDGEO   - T/F: call GPGEO/call GNHDLR.
!   POROG   - surface geopotential
!   PSP     - ln(presim)
!   PT      - temperature T

! * OUTPUT:
!   PRDLR   - array containing "r/a", "a/r". 

! * OPTIONAL OUTPUT:
!   PIF     - "presim" at full levels. 
!   PIH     - "presim" at half levels. 

! Externals
! ---------

! Method
! ------

! Reference
! ---------
!        ECMWF Research Department documentation of the IFS
!        ARPEGE documentation (IDEUL)
!        Wood and Staniforth, 2003 (in QJRMS)

! Author
! ------
!   K. Yessad (METEO-FRANCE/CNRM/GMAP). Summer 2011

! Modifications
! -------------
! End Modifications
!---------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMCST   , ONLY : RD       ,RA       ,RG 
USE YOMDYNA  , ONLY : LRWSDLR
USE YOMDIM   , ONLY : NFLEVG
USE YOMGEM   , ONLY : YRVAB
USE PAR_RDLR , ONLY : JP_DIMR  ,JP_RSAF  ,JP_RSAH  ,JP_ASRF  ,JP_ASRH

USE YOMHOOK  , ONLY : LHOOK    ,DR_HOOK

! -----------------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)        :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)        :: KST 
INTEGER(KIND=JPIM),INTENT(IN)        :: KEND 
LOGICAL,INTENT(IN)                   :: LDGEO
REAL(KIND=JPRB)   ,INTENT(IN)        :: POROG(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)        :: PSP(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)        :: PT(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)       :: PRDLR(KPROMA,0:NFLEVG,JP_DIMR) 
REAL(KIND=JPRB),OPTIONAL,INTENT(OUT) :: PIF(KPROMA,NFLEVG) 
REAL(KIND=JPRB),OPTIONAL,INTENT(OUT) :: PIH(KPROMA,0:NFLEVG) 

! -----------------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JROF

REAL(KIND=JPRB) :: ZHOOK_HANDLE

REAL(KIND=JPRB) :: ZRAG
REAL(KIND=JPRB) :: ZALPH (KPROMA, NFLEVG)  ! alpha
REAL(KIND=JPRB) :: ZLNPR (KPROMA, NFLEVG)  ! "delta"=delta(presim)/presim
REAL(KIND=JPRB) :: ZDPI  (KPROMA, NFLEVG)  ! delta(presim)
REAL(KIND=JPRB) :: ZRDPI (KPROMA, NFLEVG)  ! 1/delta(presim)
REAL(KIND=JPRB) :: ZPIH  (KPROMA, 0:NFLEVG)! presim at half levels
REAL(KIND=JPRB) :: ZPIF  (KPROMA, NFLEVG)  ! presim at full levels
REAL(KIND=JPRB) :: ZRPIF (KPROMA, NFLEVG)  ! 1/presim at full levels
REAL(KIND=JPRB) :: ZRPP  (KPROMA, NFLEVG)  ! 1/presim**2 at full levels
REAL(KIND=JPRB) :: ZRTGR (KPROMA, NFLEVG)  ! 1/delta(presim)*(YRVAB%VDELB + YRVAB%VC/presim)
REAL(KIND=JPRB) :: ZR    (KPROMA, NFLEVG)  ! gas "constatnt" of air R
REAL(KIND=JPRB) :: ZRNHPPI(KPROMA,NFLEVG)  ! "presim/pre" at full levels.
REAL(KIND=JPRB) :: ZPHIF(KPROMA,NFLEVG),ZPHIH(KPROMA,0:NFLEVG)

! -----------------------------------------------------------------------------

#include "abor1.intfb.h"
#include "gnhdlr.intfb.h"
#include "gpgeo.intfb.h"
#include "gppref.intfb.h"
#include "gppreh.intfb.h"
#include "gpxyb.intfb.h"

! -----------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GNHDLRA_STA',0,ZHOOK_HANDLE)

! -----------------------------------------------------------------------------

IF (.NOT.LRWSDLR) CALL ABOR1(' GNHDLRA_STA should not be called if LRWSDLR=F!')

ZRAG=1.0_JPRB/(RA*RG)

! * compute "presims"
DO JROF=KST,KEND
  ZPIH(JROF,NFLEVG)=EXP(PSP(JROF))
ENDDO

! ky: call to GPPREH+GPXYB+GPPREF must be replaced by:
! CALL GPHPRE(KPROMA,NFLEVG,KST,KEND,YRVAB,ZPIH,PXYB=ZXYB,PRESF=ZPIF)
! [ZDPI,ZRDPI,ZLNPR,ZALPH,ZRTGR,ZRPIF,ZRPP] must be replaced by ZXYB (last dim YYTXYB%NDIM)
! * compute "presim" at half levels:
CALL GPPREH(KPROMA,KST,KEND,NFLEVG,YRVAB%VAH,YRVAB%VBH,ZPIH)
IF (PRESENT(PIH)) PIH(KST:KEND,0:NFLEVG)=ZPIH(KST:KEND,0:NFLEVG)
! * compute "presim" at full levels:
CALL GPXYB(KPROMA,KST,KEND,NFLEVG,YRVAB%VDELB,YRVAB%VC,ZPIH,ZDPI,ZRDPI,ZLNPR, &
 & ZALPH,ZRTGR,ZRPIF,ZRPP)
CALL GPPREF(KPROMA,KST,KEND,NFLEVG,ZALPH,ZPIH,ZPIF)  
IF (PRESENT(PIF)) PIF(KST:KEND,1:NFLEVG)=ZPIF(KST:KEND,1:NFLEVG)

! * compute R:
ZR(KST:KEND,1:NFLEVG)=RD

! * Compute 'pre-presim' quantities.
ZRNHPPI(KST:KEND,1:NFLEVG)=1.0_JPRB

! * compute "r/a".
IF (LDGEO) THEN
  ! Case where we compute a guess of "r" from "prehyd".
  ZPHIH(KST:KEND,NFLEVG)=POROG(KST:KEND)
  ZR(KST:KEND,1:NFLEVG)=ZR(KST:KEND,1:NFLEVG)*ZRNHPPI(KST:KEND,1:NFLEVG)
  CALL GPGEO(KPROMA,KST,KEND,NFLEVG,ZPHIH,ZPHIF,PT,ZR,ZLNPR,ZALPH)
  PRDLR(KST:KEND,1:NFLEVG,JP_RSAF)=ZPHIF(KST:KEND,1:NFLEVG)*ZRAG+1.0_JPRB
  PRDLR(KST:KEND,0:NFLEVG,JP_RSAH)=ZPHIH(KST:KEND,0:NFLEVG)*ZRAG+1.0_JPRB
  PRDLR(KST:KEND,1:NFLEVG,JP_ASRF)=1.0_JPRB/PRDLR(KST:KEND,1:NFLEVG,JP_RSAF)
  PRDLR(KST:KEND,0:NFLEVG,JP_ASRH)=1.0_JPRB/PRDLR(KST:KEND,0:NFLEVG,JP_RSAH)
ELSE
  CALL GNHDLR(KPROMA,NFLEVG,KST,KEND,PT,ZR,ZRNHPPI,ZLNPR,ZALPH,POROG,PRDLR)
ENDIF

! -----------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GNHDLRA_STA',1,ZHOOK_HANDLE)

END SUBROUTINE GNHDLRA_STA

