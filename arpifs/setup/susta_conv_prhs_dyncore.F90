SUBROUTINE SUSTA_CONV_PRHS_DYNCORE(YDDIMV,PSP,PRDLR,PIF,PIH,PSIMF,PSIMH)

!* SUSTA_CONV_PRHS_DYNCORE 
!  - cf. option FILE to MODEL of GNH_CONV_PRHS, but for standard atmosphere.
!  - simplified version of SUSTA_CONV_PRHS designed for small planet experiments,
!    without iterations.

! Purpose
! -------
!   Converts:
!    log(standard prehyds) -> log(standard presims)

! Interface
! ---------
!  * INPUT-OUTPUT:
!     PSP    : log(prehyd)

!  * OUTPUT:
!     PRDLR  : array containing "r/a" and "a/r"
!     PIF    : prehyd at full levels
!     PIH    : prehyd at half levels
!     PSIMF  : presim at full levels
!     PSIMH  : presim at half levels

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
!   summer 2011 K. Yessad (METEO-FRANCE/CNRM/GMAP)

! Modifications
! -------------
!      T. Wilhelmsson (Sept 2013) Geometry and setup refactoring.
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
! End Modifications
!------------------------------------------------------------------------------

USE YOMDIMV  , ONLY : TDIMV
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDYNA  , ONLY : LRWSDLR, LRWSDLG
USE YOMSTA   , ONLY : YRSTA
USE PAR_RDLR , ONLY : JP_ASRF, JP_RSAF, JP_ASRH, JP_RSAH, JP_DIMR

!------------------------------------------------------------------------------

IMPLICIT NONE

TYPE(TDIMV), INTENT(INOUT) :: YDDIMV
REAL(KIND=JPRB),INTENT(INOUT) :: PSP(1)
REAL(KIND=JPRB),INTENT(OUT)   :: PRDLR(1,0:YDDIMV%NFLEVG,JP_DIMR)
REAL(KIND=JPRB),INTENT(OUT)   :: PIF(1,YDDIMV%NFLEVG)
REAL(KIND=JPRB),INTENT(OUT)   :: PIH(1,0:YDDIMV%NFLEVG)
REAL(KIND=JPRB),INTENT(OUT)   :: PSIMF(1,YDDIMV%NFLEVG)
REAL(KIND=JPRB),INTENT(OUT)   :: PSIMH(1,0:YDDIMV%NFLEVG)

!------------------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JLEV

REAL(KIND=JPRB) :: ZOROG(1)
REAL(KIND=JPRB) :: ZPREH(1,0:YDDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZPREHYDH(1,0:YDDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZPREF(1,YDDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZPREHYDF(1,YDDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZPREHYDS_ORIG(1)
REAL(KIND=JPRB) :: ZRDLR(1,0:YDDIMV%NFLEVG,JP_DIMR)
REAL(KIND=JPRB) :: ZZRSA2,ZZRSA4

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!------------------------------------------------------------------------------

#include "abor1.intfb.h"
#include "gnhdlra_sta.intfb.h"

!------------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUSTA_CONV_PRHS_DYNCORE',0,ZHOOK_HANDLE)
ASSOCIATE(NFLEVG=>YDDIMV%NFLEVG, &
 & STTEM=>YRSTA%STTEM)

!------------------------------------------------------------------------------

!* 1. GRID POINT COMPUTATIONS
!     -----------------------

IF (.NOT.LRWSDLR)&
 & CALL ABOR1(' SUSTA_CONV_PRHS_DYNCORE should not be called if LRWSDLR=F!')

ZOROG(1)=0.0_JPRB

!* 1.1 Save input surface hydrostatic pressure. 

ZPREHYDS_ORIG(1)=EXP(PSP(1))

!* 1.2 COMPUTE "r/a". 

! 1.2.A: Compute "r/a"
CALL GNHDLRA_STA(YDDIMV,1,1,1,.TRUE.,ZOROG,PSP(1),STTEM(:), &
 & ZRDLR(1,:,:),PIF=ZPREHYDF(1,:),PIH=ZPREHYDH(1,:))

! 1.2.B: Compute presim.
ZPREH(1,0)=ZPREHYDH(1,0)
IF (LRWSDLG) THEN
  DO JLEV=1,NFLEVG
    ZZRSA4=ZRDLR(1,JLEV,JP_RSAF)**4
    ZPREH(1,JLEV)=ZPREH(1,JLEV-1)+ZZRSA4*(ZPREHYDH(1,JLEV)-ZPREHYDH(1,JLEV-1))
    ZPREF(1,JLEV)=ZPREH(1,JLEV)+ZZRSA4*(ZPREHYDF(1,JLEV)-ZPREHYDH(1,JLEV))
  ENDDO
ELSE
  DO JLEV=1,NFLEVG
    ZZRSA2=ZRDLR(1,JLEV,JP_RSAF)*ZRDLR(1,JLEV,JP_RSAF)
    ZPREH(1,JLEV)=ZPREH(1,JLEV-1)+ZZRSA2*(ZPREHYDH(1,JLEV)-ZPREHYDH(1,JLEV-1))
    ZPREF(1,JLEV)=ZPREH(1,JLEV)+ZZRSA2*(ZPREHYDF(1,JLEV)-ZPREHYDH(1,JLEV))
  ENDDO
ENDIF

! 1.2.D: Compute log(presims), update "PSP"
PSP(1)=LOG(ZPREH(1,NFLEVG))

!* 1.3 FINAL SAVINGS.

PRDLR(1,1:NFLEVG,JP_RSAF)=ZRDLR(1,1:NFLEVG,JP_RSAF)
PRDLR(1,1:NFLEVG,JP_ASRF)=ZRDLR(1,1:NFLEVG,JP_ASRF)
PRDLR(1,0:NFLEVG,JP_RSAH)=ZRDLR(1,0:NFLEVG,JP_RSAH)
PRDLR(1,0:NFLEVG,JP_ASRH)=ZRDLR(1,0:NFLEVG,JP_ASRH)
PIF(1,1:NFLEVG)=ZPREHYDF(1,1:NFLEVG)
PIH(1,0:NFLEVG)=ZPREHYDH(1,0:NFLEVG)
PSIMF(1,1:NFLEVG)=ZPREF(1,1:NFLEVG)
PSIMH(1,0:NFLEVG)=ZPREH(1,0:NFLEVG)

!------------------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUSTA_CONV_PRHS_DYNCORE',1,ZHOOK_HANDLE)

END SUBROUTINE SUSTA_CONV_PRHS_DYNCORE

