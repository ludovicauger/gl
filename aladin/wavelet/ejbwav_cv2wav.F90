SUBROUTINE EJBWAV_CV2WAV(YDDIMV,PCV,KDIM)

!     Purpose.
!     --------
!       Copy control vector array into WAV-like arrays.

!     Explicit arguments :
!     --------------------
!       PCV  : CONTROL VARIABLE (INPUT)

!     Author.
!     -------
!      Alex Deckmyn 

!     Modifications.
!     --------------
!      29-Sep-2008     Original
!      18-May-2011     OOPS
!      B. Bochenek 11-04-2013 - Phasing cy40, coherence with modified modules
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE YOMDIMV  , ONLY : TDIMV
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMLUN    ,ONLY : NULOUT
USE YOMJG     ,ONLY : JB_STRUCT

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(TDIMV), INTENT(INOUT) :: YDDIMV
INTEGER(KIND=JPIM),INTENT(IN)    :: KDIM
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCV(KDIM) 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: II,JX,JY,JL,JJ
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
!#include "abor1.intfb.h"
!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('EJBWAV_CV2WAV',0,ZHOOK_HANDLE)

ASSOCIATE(NFLEVG=>YDDIMV%NFLEVG)
!     ------------------------------------------------------------------

WRITE(NULOUT,*) '---- EJBWAV_CV2WAV: inject control vector into wavelet structure'

! 2D fields (ONLY SURFACE PRESSURE !)
! ---------
II=0
DO JX=1,JB_STRUCT%LAMWAVELET_INFO%NWAVLATS
  DO JY=1,JB_STRUCT%LAMWAVELET_INFO%NWAVDIMY
    DO JJ=1,4
      II=II+1
      JB_STRUCT%LAMWAVELET_GRID%WAV_CV_VER%TMPSP(NFLEVG+1,JX,JY,JJ)=PCV(II)
    ENDDO
  ENDDO
ENDDO

! 3D fields
! ---------
DO JX=1,JB_STRUCT%LAMWAVELET_INFO%NWAVLATS
  DO JY=1,JB_STRUCT%LAMWAVELET_INFO%NWAVDIMY
    DO JL=1,NFLEVG
      DO JJ=1,4
        II=II+1
        JB_STRUCT%LAMWAVELET_GRID%WAV_CV_VER%VOR(JL,JX,JY,JJ)=PCV(II)
      ENDDO    
    ENDDO
  ENDDO
ENDDO

DO JX=1,JB_STRUCT%LAMWAVELET_INFO%NWAVLATS
  DO JY=1,JB_STRUCT%LAMWAVELET_INFO%NWAVDIMY
    DO JL=1,NFLEVG
      DO JJ=1,4
        II=II+1
        JB_STRUCT%LAMWAVELET_GRID%WAV_CV_VER%DIV(JL,JX,JY,JJ)=PCV(II)
      ENDDO    
    ENDDO
  ENDDO
ENDDO

DO JX=1,JB_STRUCT%LAMWAVELET_INFO%NWAVLATS
  DO JY=1,JB_STRUCT%LAMWAVELET_INFO%NWAVDIMY
    DO JL=1,NFLEVG
      DO JJ=1,4
        II=II+1
        JB_STRUCT%LAMWAVELET_GRID%WAV_CV_VER%TMPSP(JL,JX,JY,JJ)=PCV(II)
      ENDDO    
    ENDDO
  ENDDO
ENDDO

DO JX=1,JB_STRUCT%LAMWAVELET_INFO%NWAVLATS
  DO JY=1,JB_STRUCT%LAMWAVELET_INFO%NWAVDIMY
    DO JL=1,NFLEVG
      DO JJ=1,4
        II=II+1
        JB_STRUCT%LAMWAVELET_GRID%WAV_CV_VER%HUM(JL,JX,JY,JJ)=PCV(II)
      ENDDO    
    ENDDO
  ENDDO
ENDDO

!     ------------------------------------------------------------------
END ASSOCIATE

IF (LHOOK) CALL DR_HOOK('EJBWAV_CV2WAV',1,ZHOOK_HANDLE)
END SUBROUTINE EJBWAV_CV2WAV
