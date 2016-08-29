SUBROUTINE EJBWAV_WAV2CV(YDDIMV,PCV,KDIM)

!     Purpose.
!     --------
!       Copy WAV arrays into control vector.

!     Explicit arguments :
!     --------------------
!       PCV  : CONTROL VARIABLE (INPUT)

!     Author.
!     -------
!      Alex Deckmyn 

!     Modifications.
!     --------------
!      29-Sep-2008     Original
!      19-May-2011     OOPS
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
REAL(KIND=JPRB)   ,INTENT(INOUT)    :: PCV(KDIM) 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: II,JX,JY,JL,JJ
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

!#include "abor1.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('EJBWAV_WAV2CV',0,ZHOOK_HANDLE)

ASSOCIATE(NFLEVG=>YDDIMV%NFLEVG)
!     ------------------------------------------------------------------

WRITE(NULOUT,*) '---- EJBWAV_WAV2CV : inject wavelet coefficients into control vector'
! 2D fields
! ---------

! only surface pressure.
! this is stored in the same array as temperature
! in the vertical stratification.

II=0
DO JX=1,JB_STRUCT%LAMWAVELET_INFO%NWAVLATS
  DO JY=1,JB_STRUCT%LAMWAVELET_INFO%NWAVDIMY
    DO JJ=1,4
      II=II+1
      PCV(II)=JB_STRUCT%LAMWAVELET_GRID%WAV_CV_VER%TMPSP(NFLEVG+1,JX,JY,JJ)
    ENDDO
  ENDDO
ENDDO

! 3D fields
! ---------
! vorticity
DO JX=1,JB_STRUCT%LAMWAVELET_INFO%NWAVLATS
  DO JY=1,JB_STRUCT%LAMWAVELET_INFO%NWAVDIMY
    DO JL=1,NFLEVG
      DO JJ=1,4
        II=II+1
        PCV(II)=JB_STRUCT%LAMWAVELET_GRID%WAV_CV_VER%VOR(JL,JX,JY,JJ)
      ENDDO    
    ENDDO
  ENDDO
ENDDO

! divergence
DO JX=1,JB_STRUCT%LAMWAVELET_INFO%NWAVLATS
  DO JY=1,JB_STRUCT%LAMWAVELET_INFO%NWAVDIMY
    DO JL=1,NFLEVG
      DO JJ=1,4
        II=II+1
        PCV(II)=JB_STRUCT%LAMWAVELET_GRID%WAV_CV_VER%DIV(JL,JX,JY,JJ)
      ENDDO    
    ENDDO
  ENDDO
ENDDO

! temperature
DO JX=1,JB_STRUCT%LAMWAVELET_INFO%NWAVLATS
  DO JY=1,JB_STRUCT%LAMWAVELET_INFO%NWAVDIMY
    DO JL=1,NFLEVG
      DO JJ=1,4
        II=II+1
        PCV(II)=JB_STRUCT%LAMWAVELET_GRID%WAV_CV_VER%TMPSP(JL,JX,JY,JJ)
      ENDDO    
    ENDDO
  ENDDO
ENDDO

! humidity
DO JX=1,JB_STRUCT%LAMWAVELET_INFO%NWAVLATS
  DO JY=1,JB_STRUCT%LAMWAVELET_INFO%NWAVDIMY
    DO JL=1,NFLEVG
      DO JJ=1,4
        II=II+1
        PCV(II)=JB_STRUCT%LAMWAVELET_GRID%WAV_CV_VER%HUM(JL,JX,JY,JJ)
      ENDDO    
    ENDDO
  ENDDO
ENDDO
WRITE(NULOUT,*)'--------> CHECK: COUNT, LENGTH',II,KDIM
WRITE(NULOUT,*)'--------> CHECK: MIN MAX:',MINVAL(PCV),MAXVAL(PCV)

!     ------------------------------------------------------------------
END ASSOCIATE

IF (LHOOK) CALL DR_HOOK('EJBWAV_WAV2CV',1,ZHOOK_HANDLE)
END SUBROUTINE EJBWAV_WAV2CV
