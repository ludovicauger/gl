SUBROUTINE STEPO_FPOS(CDCONF)

!**** *STEPO_FPOS*  - Controls Fullpos job at lowest level

!     Purpose.
!     --------
!        CONTROLS THE POST-PROCESSING.

!**   Interface.
!     ----------
!        *CALL* *STEPO_FPOS(CDCONF)

!        Explicit arguments :
!        --------------------
!     CHARACTER*9 CDCONF           (in)
!   2-3 : configuration of (E)TRANSINV_FP  inverse Legendre / North/South Fourier transforms
!   4   : Not used
!   5   : configuration of post processing computation
!   6   : Not used
!   7-8 : configuration of (E)TRANSDIR_FP direct Legendre / East/West Fourier transforms
!   9   : configuration of filters in spectral space
!   1   : configuration of post-processing I/Os

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.    see includes below.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      Ryad El Khatib  *Meteo-France*
!      Original : 16-Jul-2012 from STEPO

! Modifications
! -------------
! End Modifications
!------------------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMHOOK  , ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT
USE YOMTIM   , ONLY : RSTART   ,RVSTART  ,RTIMEF
USE YOMMP    , ONLY : NOUTTYPE
USE YOMCT0   , ONLY : LALLOPR  ,LOPDIS   ,LRPLANE  ,LELAM    , &
 & LFDBOP   ,LARPEGEF ,NCONF
USE YOMCT3   , ONLY : NSTEP
USE YOMDIM   , ONLY : NPROMA   ,NGPBLKS
USE YOMOMPDIST,ONLY : GPP
USE YOMAUXB  , ONLY : GAUXBUF
USE YOMIOS   , ONLY : NPCKFGX
USE GRIDPOINT_BUFFERS_MIX , ONLY : ALLOCATED_GRIDPOINT_BUFFER, &
 & ALLOCATE_GRIDPOINT_BUFFER, DEALLOCATE_GRIDPOINT_BUFFER  
USE YOMFPC   , ONLY : CFPFMT
USE YOMFPG   , ONLY : LFPEZO
USE YOMFPEZO , ONLY : NFPROMEL ,NFPEBLKS
USE YOMFPDIM , ONLY : NFPAUXB  ,NFPDYNB  ,NFPGT0B  ,NFPGT1
USE YOMFPSC2 , ONLY : NFPROMA  ,NFPBLOCS
USE YOMDFPB  , ONLY : HFPBUF   ,NSTAHFPB ,NLENHFPB, HEFPBUF  ,NESTAHFP ,NELENHFP
USE YOMAFPB  , ONLY : NLENAFPBL,AFPBUF   ,NSTAAFPB
USE YOMGFL   , ONLY : GFL
USE YOMGMV   , ONLY : GMV,GMVS
USE SURFACE_FIELDS_MIX  , ONLY : &
 & SP_SB, SP_SG, SP_RR, SP_CI, SD_WS, SD_VD, SD_VX,&
 & SD_VF, SD_VV, SD_VP, SD_VA, SD_VC, SD_X2, SD_XA, SD_XR

!      -----------------------------------------------------------

IMPLICIT NONE

CHARACTER(LEN=9)  ,INTENT(IN)    :: CDCONF 

!      -----------------------------------------------------------

CHARACTER(LEN=1) :: CLCONF
INTEGER(KIND=JPIM) :: IOUTTYPE
REAL(KIND=JPRB) :: ZCT, ZVT, ZWT
LOGICAL :: LL_HOR, LL_VER, LL_LAG, LL_BIP,LLFDBOP

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!      -----------------------------------------------------------

INTERFACE
#include "user_clock.h"
END INTERFACE

#include "espfp.intfb.h"
#include "etransdir_fp.intfb.h"
#include "etransinv_fp.intfb.h"
#include "transdir_fp.intfb.h"
#include "transinv_fp.intfb.h"
#include "fpezo2h.intfb.h"
#include "opdis.intfb.h"
#include "scan2m_vpos.intfb.h"
#include "scan2m_hpos.intfb.h"
#include "endvpos.intfb.h"
#include "spos.intfb.h"
#include "sufpsc2b.intfb.h"
#include "wrhfp.intfb.h"
#include "wrsfp.intfb.h"
#include "wrmlfp.intfb.h"
#include "wrplfp.intfb.h"
#include "wrpvlfp.intfb.h"
#include "wrthlfp.intfb.h"

!      -----------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('STEPO_FPOS',0,ZHOOK_HANDLE)

!      -----------------------------------------------------------

!*       0.    VARIOUS INITIALIZATION
!              ----------------------

CALL USER_CLOCK(PELAPSED_TIME=ZWT,PTOTAL_CP=ZCT,PVECTOR_CP=ZVT)
ZCT=ZCT-RSTART
ZVT=ZVT-RVSTART
ZWT=ZWT-RTIMEF
RSTART=RSTART+ZCT
RVSTART=RVSTART+ZVT
RTIMEF=RTIMEF+ZWT
WRITE(NULOUT,'('' NSTEP ='',I6,'' STEPO_FPOS   '',A9)') NSTEP,CDCONF(2:9)//CDCONF(1:1)

IF (LOPDIS) THEN
  CALL OPDIS(CDCONF,'STEPO_FPOS   ',ZCT,ZVT,ZWT,RSTART,RTIMEF)
ENDIF

!  Horizontal post-processing :
LL_HOR=(CDCONF(5:5) == 'A').OR.(CDCONF(5:5) == 'I')
! Lagged vertical post-processing :
LL_LAG=(CDCONF(5:5) == 'Z').OR.(CDCONF(5:5) == 'E')
! Vertical post-processing : all the other confs.
LL_VER=(CDCONF(5:5) /= '0').AND.(.NOT.LL_HOR).AND.(.NOT.LL_LAG)
! Biperiodicization
LL_BIP=LFPEZO.AND.((CDCONF(5:5) == 'A').OR.LL_LAG)

!     ------------------------------------------------------------------

!*       1.   VERTICAL INTERPOLATION
!             ----------------------

IF (LL_VER) THEN

  ! Vertical post-processing
  IF (ALLOCATED(GPP)) DEALLOCATE(GPP)
  ALLOCATE(GPP(NPROMA,NFPGT1,NGPBLKS))
  IF (ALLOCATED_GRIDPOINT_BUFFER(GAUXBUF)) THEN
    CALL DEALLOCATE_GRIDPOINT_BUFFER(GAUXBUF)
    IF (LALLOPR) WRITE(NULOUT,9991) 'GAUXBUF  '
  ENDIF
  IF (NFPAUXB > 0) THEN
    CALL ALLOCATE_GRIDPOINT_BUFFER('GAUXBUF',GAUXBUF,NFPAUXB,NPCKFGX)
  ENDIF
  CALL SCAN2M_VPOS(CDCONF,GMV,GMVS,GFL,SP_SG,SP_RR,SD_VF,SD_VV,SD_XA,SD_XR)

ENDIF

!     ------------------------------------------------------------------

!*       2.    DIRECT TRANSFORMS.
!              ------------------

IF(CDCONF(8:8) /= '0')THEN
  IF (LELAM) THEN
    CALL ETRANSDIR_FP(GPP)
  ELSE
    CALL TRANSDIR_FP(GPP)
  ENDIF
  IF (ALLOCATED(GPP)) DEALLOCATE(GPP)
ENDIF

!     ------------------------------------------------------------------

!*       3.    SPECTRAL COMPUTATIONS.
!              ----------------------

IF (CDCONF(9:9) /= '0') THEN
  CALL SPOS
ENDIF

!     ------------------------------------------------------------------

!*       4.    INVERSE TRANSFORMS.
!              -------------------

IF(CDCONF(2:2) /= '0') THEN
  IF (ALLOCATED(GPP)) DEALLOCATE(GPP)
  ALLOCATE (GPP(NPROMA,NFPGT0B,NGPBLKS))
  IF (LELAM) THEN
    CALL ETRANSINV_FP(GPP)
  ELSE
    CALL TRANSINV_FP(GPP)
  ENDIF
ENDIF

!     ------------------------------------------------------------------

!*       5.    HORIZONTAL INTERPOLATIONS
!              -------------------------

IF(LL_HOR) THEN

  ! Horizontal post-processing
  IF (CDCONF(5:5) == 'I') THEN
    IF (.NOT.ALLOCATED(AFPBUF)) THEN
      ALLOCATE(NSTAAFPB(NFPBLOCS))
      CALL SUFPSC2B(NFPDYNB,NSTAAFPB,NLENAFPBL,NFPROMA,NFPBLOCS)
      ALLOCATE(AFPBUF(NLENAFPBL))
      IF (LALLOPR) THEN
        WRITE(NULOUT,9990) 'NSTAAFPB  ',SIZE(NSTAAFPB),SHAPE(NSTAAFPB)
        WRITE(NULOUT,9990) 'AFPBUF    ',SIZE(AFPBUF),SHAPE(AFPBUF)
      ENDIF
    ENDIF
  ELSE
    IF (.NOT.ALLOCATED(HFPBUF)) THEN
      ALLOCATE(NSTAHFPB(NFPBLOCS))
      CALL SUFPSC2B(NFPDYNB,NSTAHFPB,NLENHFPB,NFPROMA,NFPBLOCS)
      ALLOCATE(HFPBUF(NLENHFPB))
    ENDIF
  ENDIF
  CALL SCAN2M_HPOS(CDCONF(5:5), &
   & SP_SB,SP_SG,SP_RR,SP_CI,SD_WS,SD_VD,SD_VX,&
   & SD_VF,SD_VV,SD_VP,SD_VA,SD_VC,SD_X2)

  IF (ALLOCATED_GRIDPOINT_BUFFER(GAUXBUF)) THEN
    CALL DEALLOCATE_GRIDPOINT_BUFFER(GAUXBUF)
    IF (LALLOPR) WRITE(NULOUT,9991) 'GAUXBUF  '
  ENDIF

ENDIF

!     ------------------------------------------------------------------

!*       6.    LAGGED VERTICAL INTERPOLATIONS
!              ------------------------------

IF (LL_LAG) THEN

  ! Lagged vertical post-processing
  IF (.NOT.ALLOCATED(HFPBUF)) THEN
    ALLOCATE(NSTAHFPB(NFPBLOCS))
    CALL SUFPSC2B(NFPDYNB,NSTAHFPB,NLENHFPB,NFPROMA,NFPBLOCS)
    ALLOCATE(HFPBUF(NLENHFPB))
  ENDIF
  CALL ENDVPOS(CDCONF(5:5))
  IF (ALLOCATED(AFPBUF)) THEN
    DEALLOCATE(NSTAAFPB,AFPBUF)
    IF (LALLOPR) THEN 
      WRITE(NULOUT,9991) 'NSTAAFPB'
      WRITE(NULOUT,9991) 'AFPBUF  '
    ENDIF
  ENDIF

ENDIF

!     ------------------------------------------------------------------

!*       7.    BIPERIODICIZATIONS
!              ------------------

IF (LL_BIP) THEN

  ALLOCATE(NESTAHFP(NFPEBLKS))
  CALL SUFPSC2B(NFPDYNB,NESTAHFP,NELENHFP,NFPROMEL,NFPEBLKS)
  ALLOCATE(HEFPBUF(NELENHFP))
  CLCONF='A'
  CALL FPEZO2H(CLCONF)

ENDIF

!     ------------------------------------------------------------------

!*       8.    IO
!              --

IF(CDCONF(1:1) /= '0')THEN

  IF (LARPEGEF) THEN
    IF (CFPFMT == 'MODEL') THEN
      IF (LRPLANE) THEN
        CALL ESPFP
      ENDIF
      CALL WRSFP(CDCONF(1:1))
    ELSE
      CALL WRHFP(CDCONF(1:1))
    ENDIF
  ELSE
    IF(NCONF/100 == 1) THEN
      LLFDBOP=LFDBOP
      LFDBOP=.FALSE.
      IOUTTYPE=NOUTTYPE
      NOUTTYPE=1
    ENDIF 
    IF (CDCONF(1:1) == 'E') THEN
      CALL WRPLFP(CDCONF(1:1))
    ELSEIF (CDCONF(1:1) == 'Y') THEN
      CALL WRPVLFP(CDCONF(1:1))
    ELSEIF (CDCONF(1:1) == 'M') THEN
      CALL WRTHLFP(CDCONF(1:1))
    ELSE
      CALL WRMLFP(CDCONF(1:1))
    ENDIF
    IF(NCONF/100 == 1) THEN
      LFDBOP=LLFDBOP
      NOUTTYPE=IOUTTYPE
    ENDIF
  ENDIF
ENDIF

IF (ALLOCATED(HFPBUF)) THEN
  DEALLOCATE(NSTAHFPB,HFPBUF)
  IF (LALLOPR) THEN
    WRITE(NULOUT,9991) 'NSTAHFPB '
    WRITE(NULOUT,9991) 'HFPBUF   '
  ENDIF
ENDIF
IF (ALLOCATED(HEFPBUF)) THEN
  DEALLOCATE(NESTAHFP,HEFPBUF)
  IF (LALLOPR) THEN
    WRITE(NULOUT,9991) 'NESTAHFP '
    WRITE(NULOUT,9991) 'HEFPBUF  '
  ENDIF
ENDIF

!     ------------------------------------------------------------------

9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)
9991 FORMAT(1X,'ARRAY ',A10,' DEALLOCATED ')

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('STEPO_FPOS',1,ZHOOK_HANDLE)
END SUBROUTINE STEPO_FPOS
