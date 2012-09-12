SUBROUTINE SUEFPMAPF

!**** *SUEFPMAPF*  - Setup map factor for LAM geometries - Fullpos

!     Purpose. Interface to call the subroutine in charge of computing the map
!     factor in LAM models
!     --------

!**    INTERFACE : CALL SUEFPMAPF
!      ---------

!      EXTERNALS :
!      ----------

!      EXPLICIT ARGUMENTS :
!      ------------------
!                  NONE.

!      REFERENCES :
!      ----------

!      AUTHOR :
!      ------
!       T. DALKILIC(TSMS)         27.08.2012

!      ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMFPG   , ONLY : RFPGM   ,FPRPK
USE YOMFPTRANS,ONLY : NFPRESOL
USE YOMFPC    ,ONLY : NFPDOM  ,CFPFMT   ,LFPBOYD
USE YOMCT0    ,ONLY : NFPOS   ,LFPART2  ,NPRGPEW  ,NPROC
USE YOMFPD   , ONLY : NLAT    ,NFPBWY   ,NFPBLY   ,NFPBUY

!      ------------------------------------------------------------------

IMPLICIT NONE

REAL(KIND=JPRB)                :: ZHOOK_HANDLE

LOGICAL                        :: LLETRANS, LL

!      ------------------------------------------------------------------

#include "updtrans.intfb.h"
#include "suemapf.intfb.h"

!      ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUEFPMAPF',0,ZHOOK_HANDLE)

!*      1 . PREPARATIONS 
!           ------------

LL=NFPOS==2.OR.LFPART2
! Special bloc to activate the spectral smoothing in (E)E928:
IF ((CFPFMT == 'LELAM').AND.(NFPOS==928)) THEN
  IF (LFPBOYD) THEN
    IF (NPROC==1 .OR.(MOD((NFPBUY-NFPBLY+NFPBWY+1),NPROC)==0 .AND. NPRGPEW==1)) THEN
      LL=.TRUE.
    ENDIF
  ELSE
    IF (NPROC==1 .OR.(MOD(NLAT(1),NPROC)==0 .AND. NPRGPEW==1)) THEN
      LL=.TRUE.
    ENDIF
  ENDIF
ENDIF
IF (LL) THEN
! Spectral outputs need smoothed map factor
  IF (FPRPK > 0._JPRB) THEN
! Plane geometry
    IF (NFPDOM > 1) CALL ABOR1 ('SUEFPMAPF : NOT READY FOR MULTI-SPECTRAL TRANSFORMS')
    CALL UPDTRANS(NFPRESOL(1),LLETRANS)
    IF (LLETRANS) THEN
!     Notice : map factor is input/output
      CALL SUEMAPF(RFPGM,NFPRESOL(NFPDOM))
    ENDIF
  ENDIF
ENDIF

IF (LHOOK) CALL DR_HOOK('SUEFPMAPF',1,ZHOOK_HANDLE)

END SUBROUTINE SUEFPMAPF
