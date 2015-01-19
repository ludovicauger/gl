SUBROUTINE ETRANSINVH(CDCONF, YDSP)

!**** *ETRANSINVH * - Inverse transforms

!     Purpose.  Perform inverse transform (spectral to gridpoint)
!     --------

!**   Interface.  CALL ETRANSINVH(CDCONF)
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
!        Modified : 02-09-30 P. Smolikova (PGPAUX for d4 in NH)
!    R. El khatib : 03-04-24 Phasing with cy26
!        Y. Seity : 03-09-30 Phasing with cy27
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        O.Spaniel     Oct-2004 phasing for AL29
!        R. Brozkova   Jul-2005 cleaning the VDAUX specific structure
!        R. Hamdi      Feb. 2006 Phasing CY31
!        R. El Khatib 17-Jul-2012 Fullpos move away
!        B. Bochenek 15-04-2013 - Phasing cy40, coherence with modified modules
!        M. Hortal  Nov-2014 add Wedi's LGRADSP
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMSP    , ONLY : SPVOR_FLT, SPDIV_FLT, SPUB_FLT, SPVB_FLT
USE YOMSP5    ,ONLY : SPA5
USE YOMDIMF  ,ONLY : YRDIMF
USE YOMGMV   ,ONLY : YRGMV
USE YOMGMV5  ,ONLY : YRGMV5
USE YOMGFL   ,ONLY : YRGFL
USE YOMGFL5  ,ONLY : YRGFL5
USE YOMSPDDH , ONLY : SPTNDSI_VOR     ,SPTNDSI_DIV     ,SPTNDSI_T  ,&
 & SPTNDHD_VOR     ,SPTNDHD_DIV     ,SPTNDHD_T      ,SPTNDHD_GFL   ,&
 & SPTNDSI_SPD     ,SPTNDSI_SVD     ,SPTNDHD_SPD    ,SPTNDHD_SVD   ,&
 & SPTNDHD_SNHX
USE YOMGPDDH  , ONLY : GMVTNDSI_DDH     ,GFLTNDHD_DDH     ,GMVTNDHD_DDH
USE YOMLDDH  , ONLY : LRSIDDH,LRHDDDH
USE YOMDYNA   ,ONLY : LGRADSP
USE SPECTRAL_FIELDS_MOD

!     ------------------------------------------------------------------

IMPLICIT NONE

CHARACTER(LEN=9)  ,INTENT(IN)    :: CDCONF 
TYPE(SPECTRAL_FIELD), INTENT(INOUT) :: YDSP

!     ------------------------------------------------------------------

LOGICAL :: LLDERR,LLMODE,LLTRAJ
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "etransinv_mdl.intfb.h"
#include "abor1.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ETRANSINVH',0,ZHOOK_HANDLE)
ASSOCIATE( &
 & GMV=>YRGMV%GMV, GMVS=>YRGMV%GMVS, &
 & LADER=>YRDIMF%LADER, &
 & GMV5=>YRGMV5%GMV5, GMV5S=>YRGMV5%GMV5S)
!     ------------------------------------------------------------------

LLDERR = LLE(CDCONF(2:2),'F') .AND. LADER 
LLMODE = (CDCONF(2:3)=='AA').OR.(CDCONF(2:3)=='M1').OR.(CDCONF(2:3)=='GB')
LLTRAJ = (CDCONF(2:3)=='E0').OR.(CDCONF(2:3)=='K0').OR.(CDCONF(2:3)=='KD')

IF(LLMODE) THEN
  IF (LGRADSP) THEN
    CALL ETRANSINV_MDL(PSPVOR=YDSP%VOR,PSPDIV=YDSP%DIV,PSPMEANU=YDSP%UB, &
     & PSPMEANV=YDSP%VB,PSPSP=YDSP%SP,PSPHV=YDSP%HV,PSPGFL=YDSP%GFL,PGMV=GMV,&
     & PGMVS=GMVS,PGFL=YRGFL%GFL,LDERR=LLDERR,&
     & PSPTNDSI_VOR=SPTNDSI_VOR,PSPTNDSI_DIV=SPTNDSI_DIV,&
     & PSPTNDSI_T=SPTNDSI_T,PSPTNDSI_SPD=SPTNDSI_SPD,&
     & PSPTNDSI_SVD=SPTNDSI_SVD,&
     & PSPTNDHD_VOR=SPTNDHD_VOR,PSPTNDHD_DIV=SPTNDHD_DIV,&
     & PSPTNDHD_T=SPTNDHD_T,PSPTNDHD_SPD=SPTNDHD_SPD,&
     & PSPTNDHD_SVD=SPTNDHD_SVD,&
     & PSPTNDHD_SNHX=SPTNDHD_SNHX,PSPTNDHD_GFL=SPTNDHD_GFL,&
     & PGMVTNDSI=GMVTNDSI_DDH,PGMVTNDHD=GMVTNDHD_DDH,&
     & PGFLTNDHD=GFLTNDHD_DDH,LDSIDDH=LRSIDDH,LDHDDDH=LRHDDDH,&
     & PSPVOR_FLT=SPVOR_FLT,PSPDIV_FLT=SPDIV_FLT,&
     & PSPUB_FLT=SPUB_FLT,PSPVB_FLT=SPVB_FLT)
  ELSE
    CALL ETRANSINV_MDL(PSPVOR=YDSP%VOR,PSPDIV=YDSP%DIV,PSPMEANU=YDSP%UB, &
     & PSPMEANV=YDSP%VB,PSPSP=YDSP%SP,PSPHV=YDSP%HV,PSPGFL=YDSP%GFL,PGMV=GMV,&
     & PGMVS=GMVS,PGFL=YRGFL%GFL,LDERR=LLDERR,&
     & PSPTNDSI_VOR=SPTNDSI_VOR,PSPTNDSI_DIV=SPTNDSI_DIV,&
     & PSPTNDSI_T=SPTNDSI_T,PSPTNDSI_SPD=SPTNDSI_SPD,&
     & PSPTNDSI_SVD=SPTNDSI_SVD,&
     & PSPTNDHD_VOR=SPTNDHD_VOR,PSPTNDHD_DIV=SPTNDHD_DIV,&
     & PSPTNDHD_T=SPTNDHD_T,PSPTNDHD_SPD=SPTNDHD_SPD,&
     & PSPTNDHD_SVD=SPTNDHD_SVD,&
     & PSPTNDHD_SNHX=SPTNDHD_SNHX,PSPTNDHD_GFL=SPTNDHD_GFL,&
     & PGMVTNDSI=GMVTNDSI_DDH,PGMVTNDHD=GMVTNDHD_DDH,&
     & PGFLTNDHD=GFLTNDHD_DDH,LDSIDDH=LRSIDDH,LDHDDDH=LRHDDDH)
  ENDIF
ELSEIF(LLTRAJ) THEN
  CALL ETRANSINV_MDL(PSPVOR=SPA5%VOR,PSPDIV=SPA5%DIV,PSPMEANU=SPA5%UB, &
   & PSPMEANV=SPA5%VB,PSPSP=SPA5%SP,PSPHV=SPA5%HV,PSPGFL=SPA5%GFL,PGMV=GMV5,&
   & PGMVS=GMV5S,PGFL=YRGFL5%GFL5,LDERR=LLDERR)  
ELSE
  CALL ABOR1(' ETRANSINVH - CONFIGURATION NOT SUPPORTED ')
ENDIF

!     ------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('ETRANSINVH',1,ZHOOK_HANDLE)
END SUBROUTINE ETRANSINVH
