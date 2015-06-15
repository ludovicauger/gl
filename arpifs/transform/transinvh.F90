SUBROUTINE TRANSINVH(YDMTRAJ,YDGFL,YDGMV,CDCONF, YDSP)

!**** *TRANSINVH * - Inverse transforms

!     Purpose.  Perform inverse transform (spectral to gridpoint)
!     --------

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
!        K. Yessad (July 2014): Move some variables.
!        O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE MTRAJ_MOD  , ONLY : MTRAJ
USE YOMGFL     , ONLY : TGFL
USE YOMGMV     , ONLY : TGMV
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCT0   , ONLY : NCONF, LSLAG
USE YOMSP    , ONLY : SPVOR_FLT, SPDIV_FLT  
USE YOMSP5   , ONLY : SPA5
USE YOMDIMF  , ONLY : YRDIMF
USE YOMSPDDH , ONLY : YRSPDDH
USE YOMGPDDH , ONLY : YRGPDDH
USE YOMLDDH  , ONLY : YRLDDH
USE YOMDYNA   ,ONLY : LGRADSP, LRFRIC
USE SPECTRAL_FIELDS_MOD

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(TGFL) , INTENT(INOUT) :: YDGFL
TYPE(TGMV) , INTENT(INOUT) :: YDGMV
TYPE(MTRAJ), INTENT(INOUT)       :: YDMTRAJ
CHARACTER(LEN=9)  ,INTENT(IN)    :: CDCONF
TYPE(SPECTRAL_FIELD), INTENT(INOUT) :: YDSP
!     ------------------------------------------------------------------
LOGICAL :: LLDERR,LLMODE,LLTRAJ,LLFSCOMP,LLVOR
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "transinv_mdl.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('TRANSINVH',0,ZHOOK_HANDLE)
ASSOCIATE(YDGFL5=>YDMTRAJ%YRGFL5, YDGMV5=>YDMTRAJ%YRGMV5)
ASSOCIATE(LADER=>YRDIMF%LADER, LVOR=>YRDIMF%LVOR, &
 & GFL=>YDGFL%GFL, &
 & GMV=>YDGMV%GMV, GMVS=>YDGMV%GMVS, &
 & GFLTNDHD_DDH=>YRGPDDH%GFLTNDHD_DDH, GMVTNDHD_DDH=>YRGPDDH%GMVTNDHD_DDH, &
 & GMVTNDSI_DDH=>YRGPDDH%GMVTNDSI_DDH, &
 & LRDDHDYN=>YRLDDH%LRDDHDYN, LRHDDDH=>YRLDDH%LRHDDDH, LRSIDDH=>YRLDDH%LRSIDDH, &
 & SPTNDHD_DIV=>YRSPDDH%SPTNDHD_DIV, SPTNDHD_GFL=>YRSPDDH%SPTNDHD_GFL, &
 & SPTNDHD_SNHX=>YRSPDDH%SPTNDHD_SNHX, SPTNDHD_SPD=>YRSPDDH%SPTNDHD_SPD, &
 & SPTNDHD_SVD=>YRSPDDH%SPTNDHD_SVD, SPTNDHD_T=>YRSPDDH%SPTNDHD_T, &
 & SPTNDHD_VOR=>YRSPDDH%SPTNDHD_VOR, SPTNDSI_DIV=>YRSPDDH%SPTNDSI_DIV, &
 & SPTNDSI_SPD=>YRSPDDH%SPTNDSI_SPD, SPTNDSI_SVD=>YRSPDDH%SPTNDSI_SVD, &
 & SPTNDSI_T=>YRSPDDH%SPTNDSI_T, SPTNDSI_VOR=>YRSPDDH%SPTNDSI_VOR)
!     ------------------------------------------------------------------

LLDERR = LLE(CDCONF(2:2),'F') .AND. LADER
LLMODE = (CDCONF(2:3)=='AA').OR.(CDCONF(2:3)=='M1').OR.(CDCONF(2:3)=='GB')
LLTRAJ = (CDCONF(2:3)=='E0').OR.(CDCONF(2:3)=='K0').OR.(CDCONF(2:3)=='KD')
LLFSCOMP = LLDERR .AND. (LRFRIC.AND.LSLAG.AND.(NCONF == 1.OR.NCONF == 302))
LLVOR = LVOR .AND. LLDERR

IF(LLMODE) THEN
  IF (LGRADSP) THEN
    CALL TRANSINV_MDL(YDGMV,YDSP%VOR,YDSP%DIV,YDSP%SP,YDSP%HV,YDSP%GFL,&
     & GMV,GMVS,GFL,LLDERR,LLVOR,LLFSCOMP,&
     & SPTNDSI_VOR,SPTNDSI_DIV,SPTNDSI_T,&
     & SPTNDSI_SPD,SPTNDSI_SVD,&
     & SPTNDHD_VOR,SPTNDHD_DIV,SPTNDHD_T,&
     & SPTNDHD_SPD,SPTNDHD_SVD,SPTNDHD_SNHX,&
     & SPTNDHD_GFL,&
     & GMVTNDSI_DDH,GMVTNDHD_DDH,GFLTNDHD_DDH,&
     & LRDDHDYN,LRSIDDH,LRHDDDH,PSPVOR_FLT=SPVOR_FLT,PSPDIV_FLT=SPDIV_FLT)
  ELSE
    CALL TRANSINV_MDL(YDGMV,YDSP%VOR,YDSP%DIV,YDSP%SP,YDSP%HV,YDSP%GFL,&
     & GMV,GMVS,GFL,LLDERR,LLVOR,LLFSCOMP,&
     & SPTNDSI_VOR,SPTNDSI_DIV,SPTNDSI_T,&
     & SPTNDSI_SPD,SPTNDSI_SVD,&
     & SPTNDHD_VOR,SPTNDHD_DIV,SPTNDHD_T,&
     & SPTNDHD_SPD,SPTNDHD_SVD,SPTNDHD_SNHX,&
     & SPTNDHD_GFL,&
     & GMVTNDSI_DDH,GMVTNDHD_DDH,GFLTNDHD_DDH,&
     & LRDDHDYN,LRSIDDH,LRHDDDH)
  ENDIF
ELSEIF(LLTRAJ) THEN
  CALL TRANSINV_MDL(YDGMV,SPA5%VOR,SPA5%DIV,SPA5%SP,SPA5%HV,SPA5%GFL,&
   & YDGMV5%GMV5,YDGMV5%GMV5S,YDGFL5%GFL5,LLDERR,LLVOR,LLFSCOMP)
ELSE
  CALL ABOR1(' TRANSINVH - CONFIGURATION NOT SUPPORTED ')
ENDIF

!     ------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('TRANSINVH',1,ZHOOK_HANDLE)
END SUBROUTINE TRANSINVH
