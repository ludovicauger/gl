SUBROUTINE ETRANSINVH_OOPS(CDCONF,YDSP)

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
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCT0   , ONLY : NCONF, LSLAG, LRFRIC
!J USE YOMSP    , ONLY : SPVOR, SPDIV, SPHV, SPSP, SPGFL, SPVOR_FLT, SPDIV_FLT  
   USE YOMSP    , ONLY : SPVOR_FLT, SPDIV_FLT  
USE YOMSP5   , ONLY : SP5VOR, SP5DIV, SP5HV, SP5SP, SP5GFL, SP5UB, SP5VB
USe YOMDIMF  , ONLY : LADER, LVOR
USE YOMGMV   , ONLY : GMV, GMVS
USE YOMGMV5  , ONLY : GMV5, GMV5S
USE YOMGFL   , ONLY : GFL
USE YOMGFL5  , ONLY : GFL5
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
#include "etransinv_mdl.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ETRANSINVH_OOPS',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

LLDERR = LLE(CDCONF(2:2),'F') .AND. LADER
LLMODE = (CDCONF(2:3)=='AA').OR.(CDCONF(2:3)=='M1').OR.(CDCONF(2:3)=='GB')
LLTRAJ = (CDCONF(2:3)=='E0').OR.(CDCONF(2:3)=='K0').OR.(CDCONF(2:3)=='KD')

IF(LLMODE) THEN
  CALL ETRANSINV_MDL(PSPVOR=YDSP%VOR,PSPDIV=YDSP%DIV,PSPMEANU=YDSP%UB, &
     & PSPMEANV=YDSP%VB,PSPSP=YDSP%SP,PSPHV=YDSP%HV,PSPGFL=YDSP%GFL,PGMV=GMV,&
     & PGMVS=GMVS,PGFL=GFL,LDERR=LLDERR,&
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
  CALL ETRANSINV_MDL(PSPVOR=SP5VOR,PSPDIV=SP5DIV,PSPMEANU=SP5UB, &
   & PSPMEANV=SP5VB,PSPSP=SP5SP,PSPHV=SP5HV,PSPGFL=SP5GFL,PGMV=GMV5,&
   & PGMVS=GMV5S,PGFL=GFL5,LDERR=LLDERR)
ELSE
  CALL ABOR1(' ETRANSINVH - CONFIGURATION NOT SUPPORTED ')
ENDIF

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ETRANSINVH_OOPS',1,ZHOOK_HANDLE)
END SUBROUTINE ETRANSINVH_OOPS
