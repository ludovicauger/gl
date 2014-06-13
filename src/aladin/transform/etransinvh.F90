SUBROUTINE ETRANSINVH(CDCONF)

!**** *ETRANSINVH * - Inverse transforms

!     Purpose.  Perform inverse transform (spectral to gridpoint)
!     --------

!**   Interface.  CALL TRANSINVH(CDCONF)
!     ---------- 

!     Explicit arguments : CDCONF - configuration of work
!     --------------------
!        Called by STEPO/STEPOTL.

!     Externals.
!     ----------
!     ETRANSINV_MDL - transforms for thr model   
!     ETRANSINV_FP  - transforms for Full-Pos   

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
!        M. Hortal     Nov. 2013 Adaptation of Wedi's LGRADPS
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMSP     ,ONLY : SPVOR    ,SPDIV    ,SPHV     ,SPSP     ,SPGFL  ,&
 & SPVOR_FLT  ,SPDIV_FLT  ,SPUB  ,SPVB   ,&
 & SP5VOR  ,SP5DIV  ,SP5HV  ,SP5SP  ,SP5GFL  ,SP5UB,SP5VB
USE YOMDIM     ,ONLY : LADER  ,NPROMA   ,NGPBLKS
USE YOMOMPDIST ,ONLY :  GPP 
USE YOMFPDIM ,ONLY : NFPGT0B
USE YOMGMV   ,ONLY : GMV,GMVS,GMV5,GMV5S
USE YOMGFL   ,ONLY : GFL,GFL5
USE YOMSPDDH , ONLY : SPTNDSI_VOR     ,SPTNDSI_DIV     ,SPTNDSI_T  ,&
 & SPTNDHD_VOR     ,SPTNDHD_DIV     ,SPTNDHD_T      ,SPTNDHD_GFL   ,&
 & SPTNDSI_SPD     ,SPTNDSI_SVD     ,SPTNDHD_SPD    ,SPTNDHD_SVD   ,&
 & SPTNDHD_SNHX
USE YOMGPDDH  , ONLY : GMVTNDSI_DDH     ,GFLTNDHD_DDH     ,GMVTNDHD_DDH
USE YOMLDDH  , ONLY : LRSIDDH,LRHDDDH
USE YOMDYNDIFF  ,ONLY : LGRADSP

!     ------------------------------------------------------------------

IMPLICIT NONE

!  CDCONF(2:2) Definition for INVERSE LEGENDRE TRANSFORM 

!                      Spectral data 
!                  SPA3    SPA5    SPA7
!                 ------------------------
!   Derivatives  |Yes No |Yes No |Yes No | 
! ----------------------------------------
!                |       |       |       |
!    F       T0  | A  G  | B  H  | C  I  |
!    o D         |       |       |       |
!    u a         |-----------------------|
!    r t         |       |       |       |
!    i a     T5  | D  J  | E  K  | F  L  |
!    e           |       |       |       |
!    r           |-----------------------|

CHARACTER(LEN=9)  ,INTENT(IN)    :: CDCONF 

!     ------------------------------------------------------------------

LOGICAL :: LLDERR,LLADGJ,LLBEHK,LLCFIL,LLP
LOGICAL :: LLHFP
INTEGER(KIND=JPIM) :: IMAXFLDS
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "etransinv_mdl.intfb.h"
#include "etransinv_fp.intfb.h"
#include "abor1.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ETRANSINVH',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

LLDERR = LLE(CDCONF(2:2),'F') .AND. LADER 
LLADGJ = CDCONF(2:2) == 'A'.OR.CDCONF(2:2) == 'D'.OR.CDCONF(2:2) == 'G'.OR.&
 & CDCONF(2:2) == 'J'.OR.CDCONF(2:2) == 'M'  
LLBEHK = CDCONF(2:2) == 'B'.OR.CDCONF(2:2) == 'E'.OR.CDCONF(2:2) == 'H'.OR.&
 & CDCONF(2:2) == 'K'  
LLCFIL = CDCONF(2:2) == 'C'.OR.CDCONF(2:2) == 'F'.OR.CDCONF(2:2) == 'I'.OR.&
 & CDCONF(2:2) == 'L'  
LLP    = CDCONF(2:2) == 'P'

LLHFP =   (CDCONF(5:5) == 'A').OR.(CDCONF(5:5) == 'Z')&
 & .OR.(CDCONF(5:5) == 'P').OR.(CDCONF(5:5) == 'C')&
 & .OR.(CDCONF(5:5) == 'X').OR.(CDCONF(5:5) == 'E')  

IF (CDCONF(3:3) == 'P') THEN
! Fullpos specific dimensionning
  IMAXFLDS=NFPGT0B
  IF (ALLOCATED(GPP)) THEN
    IF (SIZE(GPP) /= NPROMA*IMAXFLDS*NGPBLKS) DEALLOCATE(GPP)
  ENDIF
  IF (.NOT.ALLOCATED(GPP)) THEN
    ALLOCATE (GPP(NPROMA,IMAXFLDS,NGPBLKS))
  ENDIF
ENDIF

IF(LLADGJ) THEN
  IF (CDCONF(3:3) == 'A'.OR.CDCONF(3:3) == 'B'.OR.CDCONF(3:3) == 'P'.OR.&
     & CDCONF(3:3) == '1') THEN  
    IF( LGRADSP .AND. (CDCONF(8:8) /= 'P') ) THEN
      CALL ETRANSINV_MDL(PSPVOR=SPVOR,PSPDIV=SPDIV,PSPMEANU=SPUB, &
         & PSPMEANV=SPVB,PSPSP=SPSP,PSPHV=SPHV,PSPGFL=SPGFL,PGMV=GMV,&
         & PGMVS=GMVS,PGFL=GFL,LDERR=LLDERR,&
         & PSPTNDSI_VOR=SPTNDSI_VOR,PSPTNDSI_DIV=SPTNDSI_DIV,&
         & PSPTNDSI_T=SPTNDSI_T,PSPTNDSI_SPD=SPTNDSI_SPD,&
         & PSPTNDSI_SVD=SPTNDSI_SVD,&
         & PSPTNDHD_VOR=SPTNDHD_VOR,PSPTNDHD_DIV=SPTNDHD_DIV,&
         & PSPTNDHD_T=SPTNDHD_T,PSPTNDHD_SPD=SPTNDHD_SPD,&
         & PSPTNDHD_SVD=SPTNDHD_SVD,&
         & PSPTNDHD_SNHX=SPTNDHD_SNHX,PSPTNDHD_GFL=SPTNDHD_GFL,&
         & PGMVTNDSI=GMVTNDSI_DDH,PGMVTNDHD=GMVTNDHD_DDH,&
         & PGFLTNDHD=GFLTNDHD_DDH,LDSIDDH=LRSIDDH,LDHDDDH=LRHDDDH,&
         & PSPVOR_FLT=SPVOR_FLT,PSPDIV_FLT=SPDIV_FLT)
    ELSE
    CALL ETRANSINV_MDL(PSPVOR=SPVOR,PSPDIV=SPDIV,PSPMEANU=SPUB, &
       & PSPMEANV=SPVB,PSPSP=SPSP,PSPHV=SPHV,PSPGFL=SPGFL,PGMV=GMV,&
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
    ENDIF
  ELSEIF (CDCONF(3:3) == 'C' .OR. CDCONF(3:3) == 'D') THEN
    CALL ABOR1(' TRANSINVH - CONFIGURATION NOT SUPPORTED 0')
  ELSE
    CALL ABOR1(' TRANSINVH - CONFIGURATION NOT SUPPORTED 1')
  ENDIF
ELSEIF(LLBEHK) THEN
  CALL ETRANSINV_MDL(PSPVOR=SP5VOR,PSPDIV=SP5DIV,PSPMEANU=SP5UB, &
   & PSPMEANV=SP5VB,PSPSP=SP5SP,PSPHV=SP5HV,PSPGFL=SP5GFL,PGMV=GMV5,&
   & PGMVS=GMV5S,PGFL=GFL5,LDERR=LLDERR)  
ELSEIF(LLCFIL)THEN
  CALL ABOR1(' ETRANSINVH - CONFIGURATION NOT SUPPORTED 0')   
ELSEIF(LLP) THEN
  ! Full-Pos
  CALL ETRANSINV_FP(GPP)
ELSE
  CALL ABOR1(' ETRANSINVH - CONFIGURATION NOT SUPPORTED 4')
ENDIF

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ETRANSINVH',1,ZHOOK_HANDLE)
END SUBROUTINE ETRANSINVH
