SUBROUTINE TRANSINVH_OOPS(CDCONF,YDSP)

!**** *TRANSINVH_OOPS * - Inverse transforms

!     Purpose.  Perform inverse transform (spectral to gridpoint)
!     --------

!**   Interface.  CALL TRANSINVH_OOPS(CDCONF)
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
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCT0   , ONLY : NCONF, LSLAG, LRFRIC
!J USE YOMSP    , ONLY : SPVOR, SPDIV, SPHV, SPSP, SPGFL, SPVOR_FLT, SPDIV_FLT  
   USE YOMSP    , ONLY : SPVOR_FLT, SPDIV_FLT  
USE YOMSP5   , ONLY : SPA5
USe YOMDIMF  , ONLY : YRDIMF
USE YOMGMV   , ONLY : YRGMV
USE YOMGMV5  , ONLY : YRGMV5
USE YOMGFL   , ONLY : YRGFL
USE YOMGFL5  , ONLY : YRGFL5
USE YOMSPDDH , ONLY : SPTNDSI_VOR, SPTNDSI_DIV, SPTNDSI_T, SPTNDSI_SPD, &
 & SPTNDSI_SVD, SPTNDHD_VOR, SPTNDHD_DIV, SPTNDHD_T, SPTNDHD_GFL, &
 & SPTNDHD_SPD, SPTNDHD_SVD, SPTNDHD_SNHX
USE YOMGPDDH , ONLY : GMVTNDSI_DDH, GFLTNDHD_DDH, GMVTNDHD_DDH
USE YOMLDDH  , ONLY : LRSIDDH, LRHDDDH, LRDDHDYN
USE YOMDYNA   ,ONLY : LGRADSP
USE SPECTRAL_FIELDS_DATA, ONLY: SPECTRAL_FIELD

!     ------------------------------------------------------------------

IMPLICIT NONE

CHARACTER(LEN=9)  ,INTENT(IN)    :: CDCONF
TYPE(spectral_field), INTENT(INOUT)  :: YDSP

!     ------------------------------------------------------------------

LOGICAL :: LLDERR,LLMODE,LLTRAJ,LLFSCOMP,LLVOR
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "transinv_mdl.intfb.h"

!     ------------------------------------------------------------------
ASSOCIATE(GMV=>YRGMV%GMV, GMVS=>YRGMV%GMVS, &
 & LADER=>YRDIMF%LADER, LVOR=>YRDIMF%LVOR, &
 & GMV5=>YRGMV5%GMV5, GMV5S=>YRGMV5%GMV5S, &
 & GFL5=>YRGFL5%GFL5, &
 & GFL=>YRGFL%GFL)
IF (LHOOK) CALL DR_HOOK('TRANSINVH_OOPS',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

LLDERR = LLE(CDCONF(2:2),'F') .AND. LADER
LLMODE = (CDCONF(2:3)=='AA').OR.(CDCONF(2:3)=='M1').OR.(CDCONF(2:3)=='GB')
LLTRAJ = (CDCONF(2:3)=='E0').OR.(CDCONF(2:3)=='K0').OR.(CDCONF(2:3)=='KD')
LLFSCOMP = LLDERR .AND. (LRFRIC.AND.LSLAG.AND.(NCONF == 1.OR.NCONF == 302))
LLVOR=LVOR.AND.LLDERR

IF(LLMODE) THEN
  IF (LGRADSP) THEN
    CALL TRANSINV_MDL(YDSP%VOR,YDSP%DIV,YDSP%SP,YDSP%HV,YDSP%GFL,&
     & GMV,GMVS,GFL,LLDERR,LLVOR,LLFSCOMP,&
     & SPTNDSI_VOR,SPTNDSI_DIV,SPTNDSI_T,&
     & SPTNDSI_SPD,SPTNDSI_SVD,&
     & SPTNDHD_VOR,SPTNDHD_DIV,SPTNDHD_T,&
     & SPTNDHD_SPD,SPTNDHD_SVD,SPTNDHD_SNHX,&
     & SPTNDHD_GFL,&
     & GMVTNDSI_DDH,GMVTNDHD_DDH,GFLTNDHD_DDH,&
     & LRDDHDYN,LRSIDDH,LRHDDDH,PSPVOR_FLT=SPVOR_FLT,PSPDIV_FLT=SPDIV_FLT)
  ELSE
    CALL TRANSINV_MDL(YDSP%VOR,YDSP%DIV,YDSP%SP,YDSP%HV,YDSP%GFL,&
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
  CALL TRANSINV_MDL(SPA5%VOR,SPA5%DIV,SPA5%SP,SPA5%HV,SPA5%GFL,&
   & GMV5,GMV5S,GFL5,LLDERR,LLVOR,LLFSCOMP)
ELSE
  CALL ABOR1(' TRANSINVH_OOPS - CONFIGURATION NOT SUPPORTED ')
ENDIF

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('TRANSINVH_OOPS',1,ZHOOK_HANDLE)
END ASSOCIATE
END SUBROUTINE TRANSINVH_OOPS
