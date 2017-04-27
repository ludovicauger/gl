SUBROUTINE SUFPMAPF

!**** *SUFPMAPF*  - Setup map factor for LAM geometries - Fullpos

!     Purpose. Interface to call the subroutine in charge of computing the map
!     factor in LAM models
!     --------

!**    INTERFACE : CALL SUFPMAPF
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

! Modifications
! -------------
!       R. El Khatib 25-Apr-2012 Bugfix for Mercator projection
!      R. El Khatib 27-Sep-2013 Boyd periodization in Fullpos-2
!       T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
!      R. El Khatib 04-Aug-2014 Pruning of the conf. 927/928
! End Modifications
!      ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMFPG   , ONLY : RFPGM
USE YOMFPTRANS,ONLY : NFPRESOL

!      ------------------------------------------------------------------

IMPLICIT NONE

REAL(KIND=JPRB)                :: ZHOOK_HANDLE

LOGICAL                        :: LLETRANS

!      ------------------------------------------------------------------

#include "updtrans.intfb.h"
#include "suemapf.intfb.h"

!      ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUFPMAPF',0,ZHOOK_HANDLE)

IF (SIZE(NFPRESOL) > 1) CALL ABOR1 ('SUFPMAPF : NOT READY FOR MULTI-SPECTRAL TRANSFORMS')
CALL UPDTRANS(NFPRESOL(1),LLETRANS)
IF (LLETRANS) THEN
  ! Notice : map factor is input/output
    CALL SUEMAPF(RFPGM,NFPRESOL(1))
ENDIF

IF (LHOOK) CALL DR_HOOK('SUFPMAPF',1,ZHOOK_HANDLE)

END SUBROUTINE SUFPMAPF
