SUBROUTINE ETRANSINVH_OOPS(YDGEOMETRY,YDMTRAJ,YDGFL,YDGMV,CDCONF,YDSP)

!**** *ETRANSINVH_OOPS * - Inverse transforms

!     Purpose.  Perform inverse transform (spectral to gridpoint)
!     --------

!**   Interface.  CALL ETRANSINVH_OOPS(CDCONF)
!     ---------- 

!     Explicit arguments :
!     --------------------
!        CDCONF     - configuration of work
!                     Current values in use for CDCONF(2:3): AA, M1, K0, E0, GB, KD

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud *ECMWF*

!     Modifications.
!     --------------
!        Original : 00-10-25
!        R. El Khatib : 01-03-07 Fix
!        P.Smolikova  : 02-09-30 Interface to INI2SCAN2M for d4 in NH
!        R. El Khatib : 02-21-20 Fullpos B-level distribution + remove IO scheme
!        Modified : 03-08-01 M.Hamrud - GFL introduction
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Hamrud      10-Jan-2004 CY28R1 Cleaning
!        K.Yessad (Dec 2003): cleaning in horizontal diffusion.
!        N Wedi (Nov 2011) : add LGRADSP and LLVFP
!        R. El Khatib 17-Jul-2012 Fullpos move away
!        B. Bochenek (Apr 2015): Phasing: move some variables.
!        O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!        O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE MTRAJ_MOD  , ONLY : MTRAJ
USE YOMGFL     , ONLY : TGFL
USE YOMGMV     , ONLY : TGMV
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMSP5   , ONLY : SPA5
USE YOMDIMF  , ONLY : YRDIMF
USE YOMSPDDH , ONLY : YRSPDDH
USE YOMGPDDH , ONLY : YRGPDDH
USE YOMLDDH  , ONLY : YRLDDH
USE SPECTRAL_FIELDS_DATA, ONLY: SPECTRAL_FIELD

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT) :: YDGEOMETRY
TYPE(TGFL) , INTENT(INOUT) :: YDGFL
TYPE(TGMV) , INTENT(INOUT) :: YDGMV
TYPE(MTRAJ), INTENT(INOUT)       :: YDMTRAJ
CHARACTER(LEN=9)  ,INTENT(IN)    :: CDCONF
TYPE(SPECTRAL_FIELD), INTENT(INOUT)  :: YDSP
!     ------------------------------------------------------------------
LOGICAL :: LLDERR,LLMODE,LLTRAJ
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "etransinv_mdl.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ETRANSINVH_OOPS',0,ZHOOK_HANDLE)
ASSOCIATE(YDGFL5=>YDMTRAJ%YRGFL5, YDGMV5=>YDMTRAJ%YRGMV5, YDDIM=>YDGEOMETRY%YRDIM, YDDIMV=>YDGEOMETRY%YRDIMV, &
  & YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE( &
 & GMV=>YDGMV%GMV, GMVS=>YDGMV%GMVS, &
 & LADER=>YRDIMF%LADER, LVOR=>YRDIMF%LVOR, &
 & GMV5=>YDGMV5%GMV5, GMV5S=>YDGMV5%GMV5S, &
 & SPTNDHD_DIV=>YRSPDDH%SPTNDHD_DIV, SPTNDHD_GFL=>YRSPDDH%SPTNDHD_GFL, &
 & SPTNDHD_SNHX=>YRSPDDH%SPTNDHD_SNHX, SPTNDHD_SPD=>YRSPDDH%SPTNDHD_SPD, &
 & SPTNDHD_SVD=>YRSPDDH%SPTNDHD_SVD, SPTNDHD_T=>YRSPDDH%SPTNDHD_T, &
 & SPTNDHD_VOR=>YRSPDDH%SPTNDHD_VOR, SPTNDSI_DIV=>YRSPDDH%SPTNDSI_DIV, &
 & SPTNDSI_SPD=>YRSPDDH%SPTNDSI_SPD, SPTNDSI_SVD=>YRSPDDH%SPTNDSI_SVD, &
 & SPTNDSI_T=>YRSPDDH%SPTNDSI_T, SPTNDSI_VOR=>YRSPDDH%SPTNDSI_VOR, &
 & GMVTNDSI_DDH=>YRGPDDH%GMVTNDSI_DDH, GMVTNDHD_DDH=>YRGPDDH%GMVTNDHD_DDH, &
 & GFLTNDHD_DDH=>YRGPDDH%GFLTNDHD_DDH, LRSIDDH=>YRLDDH%LRSIDDH, &
 & LRHDDDH=>YRLDDH%LRHDDDH, LRDDHDYN=>YRLDDH%LRDDHDYN)
!     ------------------------------------------------------------------

LLDERR = LLE(CDCONF(2:2),'F') .AND. LADER
LLMODE = (CDCONF(2:3)=='AA').OR.(CDCONF(2:3)=='M1').OR.(CDCONF(2:3)=='GB')
LLTRAJ = (CDCONF(2:3)=='E0').OR.(CDCONF(2:3)=='K0').OR.(CDCONF(2:3)=='KD')

IF(LLMODE) THEN
  CALL ETRANSINV_MDL(YDGEOMETRY,YDGMV,PSPVOR=YDSP%VOR,PSPDIV=YDSP%DIV,PSPMEANU=YDSP%UB, &
     & PSPMEANV=YDSP%VB,PSPSP=YDSP%SP,PSPHV=YDSP%HV,PSPGFL=YDSP%GFL,PGMV=GMV,&
     & PGMVS=GMVS,PGFL=YDGFL%GFL,LDERR=LLDERR,&
     & PSPTNDSI_VOR=SPTNDSI_VOR,PSPTNDSI_DIV=SPTNDSI_DIV,&
     & PSPTNDSI_T=SPTNDSI_T,PSPTNDSI_SPD=SPTNDSI_SPD,&
     & PSPTNDSI_SVD=SPTNDSI_SVD,&
     & PSPTNDHD_VOR=SPTNDHD_VOR,PSPTNDHD_DIV=SPTNDHD_DIV,&
     & PSPTNDHD_T=SPTNDHD_T,PSPTNDHD_SPD=SPTNDHD_SPD,&
     & PSPTNDHD_SVD=SPTNDHD_SVD,&
     & PSPTNDHD_SNHX=SPTNDHD_SNHX,PSPTNDHD_GFL=SPTNDHD_GFL,&
     & PGMVTNDSI=GMVTNDSI_DDH,PGMVTNDHD=GMVTNDHD_DDH,&
     & PGFLTNDHD=GFLTNDHD_DDH,LDSIDDH=LRSIDDH,LDHDDDH=LRHDDDH)
ELSEIF(LLTRAJ) THEN
  CALL ETRANSINV_MDL(YDGEOMETRY,YDGMV,PSPVOR=SPA5%VOR,PSPDIV=SPA5%DIV,PSPMEANU=SPA5%UB, &
   & PSPMEANV=SPA5%VB,PSPSP=SPA5%SP,PSPHV=SPA5%HV,PSPGFL=SPA5%GFL,PGMV=GMV5,&
   & PGMVS=GMV5S,PGFL=YDGFL5%GFL5,LDERR=LLDERR)
ELSE
  CALL ABOR1(' ETRANSINVH - CONFIGURATION NOT SUPPORTED ')
ENDIF

!     ------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('ETRANSINVH_OOPS',1,ZHOOK_HANDLE)
END SUBROUTINE ETRANSINVH_OOPS
