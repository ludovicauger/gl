SUBROUTINE GNHGW2SVD( &
 ! ----- INPUT ---------------------------------------------------------------
 & KST,KEND,KVDVAR,PSP,PT,PSPD,PNHX,PGW, &
 ! ----- OUTPUT --------------------------------------------------------------
 & PSVD &
 & )

!* GNHGW2SVD - Conversion gw ---> svd.

! Purpose
! -------
!   Convert "g times vertical velocity w" to vertical divergence variable svd.

! Interface
! ---------
!   KST    - start of work
!   KEND   - end of work
!   KVDVAR - controls the prognostic variable for "svd" equation.
!   PSP    - ln(prehyds)
!   PT     - temperature at full levels
!   PSPD   - NH pressure departure variable at full levels
!   PNHX   - X-term (used only for d4) at full levels
!   PGW    - g times vertical velocity w at half levels
!   PSVD   - vertical divergence variable "svd" (d3 or d4) at full levels

! Externals
! ---------

! Method
! ------

! Reference
! ---------

! Author
! ------
!   11-Oct-2002 J. Masek (SHMI)

! Modifications
! -------------
!   01-Oct-2003 M. Hamrud  CY28 Cleaning
!   03-Jun-2004 J. Masek   NH cleaning (NPDVAR, NVDVAR)
!   25-Jan-2005 K. Yessad  Cleanings, more modularisation.
!   09-Oct-2007 J. Vivoda and K. Yessad  VFE in NH model
! End Modifications
!------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMCST   , ONLY : RD
USE YOMDIM   , ONLY : NPROMA   ,NFLEVG
USE YOMGEM   , ONLY : VAH      ,VBH      ,VC       ,VDELB    ,VRDETAH
USE YOMCVER  , ONLY : LVERTFE  ,LVFE_GW
USE YOMHOOK  , ONLY : LHOOK    ,DR_HOOK

! -----------------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KST
INTEGER(KIND=JPIM),INTENT(IN)    :: KEND
INTEGER(KIND=JPIM),INTENT(IN)    :: KVDVAR
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSP (NPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PT  (NPROMA,   NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPD(NPROMA,   NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PNHX(NPROMA,   NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGW (NPROMA, 0:NFLEVG)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSVD(NPROMA,   NFLEVG)

! -----------------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JLEV, JROF

REAL(KIND=JPRB) :: ZHOOK_HANDLE

REAL(KIND=JPRB) :: ZDELP (NPROMA,   NFLEVG)
REAL(KIND=JPRB) :: ZRDELP(NPROMA,   NFLEVG)
REAL(KIND=JPRB) :: ZLNPR (NPROMA,   NFLEVG)
REAL(KIND=JPRB) :: ZALPH (NPROMA,   NFLEVG)
REAL(KIND=JPRB) :: ZRTGR (NPROMA,   NFLEVG)
REAL(KIND=JPRB) :: ZRPRE (NPROMA,   NFLEVG)
REAL(KIND=JPRB) :: ZRPP  (NPROMA,   NFLEVG)
REAL(KIND=JPRB) :: ZPREF (NPROMA,   NFLEVG)
REAL(KIND=JPRB) :: ZNHPREF(NPROMA,  NFLEVG)
REAL(KIND=JPRB) :: ZNHPPI(NPROMA,   NFLEVG)
REAL(KIND=JPRB) :: ZRNHPPI(NPROMA,  NFLEVG)
REAL(KIND=JPRB) :: ZPDEP (NPROMA,   NFLEVG)
REAL(KIND=JPRB) :: ZGDW  (NPROMA,   NFLEVG)
REAL(KIND=JPRB) :: ZPREH (NPROMA, 0:NFLEVG)
REAL(KIND=JPRB) :: ZGWF  (NPROMA,   NFLEVG)

! -----------------------------------------------------------------------------

#include "gnhpre.intfb.h"
#include "gppref.intfb.h"
#include "gppreh.intfb.h"
#include "gpxyb.intfb.h"
#include "verder.intfb.h"

! -----------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GNHGW2SVD',0,ZHOOK_HANDLE)

! -----------------------------------------------------------------------------

! -----
! compute pressures
! -----

! convert ln(prehyds) to prehyds
DO JROF=KST,KEND
  ZPREH(JROF,NFLEVG)=EXP(PSP(JROF))
ENDDO

! compute half and full level pressures "pre"
CALL GPPREH(NPROMA,KST,KEND,NFLEVG,VAH,VBH,ZPREH)  
CALL GPXYB(NPROMA,KST,KEND,NFLEVG,VDELB,VC,ZPREH,ZDELP,ZRDELP,ZLNPR, &
 & ZALPH,ZRTGR,ZRPRE,ZRPP)  
CALL GPPREF(NPROMA,KST,KEND,NFLEVG,VAH,VBH,ZALPH,ZPREH,ZPREF)  

! transform NH pressure departure to (pre-prehyd)
CALL GNHPRE(NPROMA,NFLEVG,KST,KEND,PSPD,ZPREF,ZNHPREF,ZNHPPI,ZRNHPPI,ZPDEP)

! -----
! transform gw ---> svd
! -----

! transform into gw into -g.dw (valid for lvertfe=f only)
IF( LVERTFE.AND.LVFE_GW )THEN
  DO JLEV=1,NFLEVG
    DO JROF=KST,KEND
      ZGWF(JROF,JLEV)=-PGW(JROF,JLEV)
    ENDDO
  ENDDO
  CALL VERDER(NPROMA,KST,KEND,NFLEVG,ZGWF,ZGDW)
  DO JLEV=1,NFLEVG
    DO JROF=KST,KEND
      ZGDW(JROF,JLEV)=ZGDW(JROF,JLEV)/VRDETAH(JLEV)
    ENDDO
  ENDDO
ELSE
  DO JLEV=1,NFLEVG
    DO JROF=KST,KEND
      ZGDW(JROF,JLEV)=PGW(JROF,JLEV-1)-PGW(JROF,JLEV)
    ENDDO
  ENDDO
ENDIF

! transform "-g.dw" into "dver"
DO JLEV=1,NFLEVG
  DO JROF=KST,KEND
    PSVD(JROF,JLEV)=ZGDW(JROF,JLEV)/ &
     & (RD*PT(JROF,JLEV)*ZLNPR(JROF,JLEV) )* &
     & (ZPDEP(JROF,JLEV)/ZPREF(JROF,JLEV) + 1.0_JPRB )
  ENDDO
ENDDO

! transform "dver" into "svd" (currently for "d4" only)

IF ( KVDVAR == 4 ) THEN
  PSVD(KST:KEND,1:NFLEVG)=PSVD(KST:KEND,1:NFLEVG)+PNHX(KST:KEND,1:NFLEVG)
ENDIF

! -----------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GNHGW2SVD',1,ZHOOK_HANDLE)

END SUBROUTINE GNHGW2SVD

