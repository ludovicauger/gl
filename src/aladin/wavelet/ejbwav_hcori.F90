SUBROUTINE EJBWAV_HCORI

!     Purpose.
!     --------
!      Apply horizontal correlation matrices in LAM wavelet space 

!     Explicit arguments :
!     --------------------

! Method :
! --------
! The control vector is horizontally stratified.
! So it is in fact almost trivial to take out the  sigma-b
! The Control Vector is in fact complex-valued.
! The first 2 sectors are the real and im. part of the first 3 orientations.
! They get scaled by the same real value of the sigma-b.

! Reference :
! -----------
!   Alex Deckmyn & Loik Berre : complex wavelets for B.E.C.

!     Author.
!     -------
!      Alex Deckmyn 

!     Modifications.
!     --------------
!      29-Sep-2008     Original
!     ------------------------------------------------------------------

USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  , ONLY : JPIM         ,JPRB
USE YEMWAVELET, ONLY : WAV_CV_HOR   ,NFLEVW        ,LWAV_SP ,WAV_B_SIGMAB, &
                  &    WAV_CV_HOR_3D,WAV_CV_HOR_2D
USE YOMLUN    , ONLY : NULOUT

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM)   :: JL
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

!#include "abor1.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('EJBWAV_HCORI',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

WRITE(NULOUT,*) '---- EJBWAV_HCORI: horizontal correlations'
WRITE(NULOUT,*) '--------> PRETEST: MIN MAX= ',MINVAL(WAV_CV_HOR_3D),MAXVAL(WAV_CV_HOR_3D)
IF (LWAV_SP) WRITE(NULOUT,*) '--------> PRETEST: MIN MAX= ',MINVAL(WAV_CV_HOR_2D),MAXVAL(WAV_CV_HOR_2D)
DO JL=1,NFLEVW
  WAV_CV_HOR%vor(:,:,JL,1) = WAV_B_SIGMAB%vor(:,:,JL,1)*WAV_CV_HOR%vor(:,:,JL,1) 
  WAV_CV_HOR%vor(:,:,JL,2) = WAV_B_SIGMAB%vor(:,:,JL,1)*WAV_CV_HOR%vor(:,:,JL,2) 
  WAV_CV_HOR%vor(:,:,JL,3) = WAV_B_SIGMAB%vor(:,:,JL,2)*WAV_CV_HOR%vor(:,:,JL,3) 
  WAV_CV_HOR%vor(:,:,JL,4) = WAV_B_SIGMAB%vor(:,:,JL,2)*WAV_CV_HOR%vor(:,:,JL,4) 

  WAV_CV_HOR%div(:,:,JL,1) = WAV_B_SIGMAB%div(:,:,JL,1)*WAV_CV_HOR%div(:,:,JL,1) 
  WAV_CV_HOR%div(:,:,JL,2) = WAV_B_SIGMAB%div(:,:,JL,1)*WAV_CV_HOR%div(:,:,JL,2) 
  WAV_CV_HOR%div(:,:,JL,3) = WAV_B_SIGMAB%div(:,:,JL,2)*WAV_CV_HOR%div(:,:,JL,3) 
  WAV_CV_HOR%div(:,:,JL,4) = WAV_B_SIGMAB%div(:,:,JL,2)*WAV_CV_HOR%div(:,:,JL,4) 

  WAV_CV_HOR%tmp(:,:,JL,1) = WAV_B_SIGMAB%tmp(:,:,JL,1)*WAV_CV_HOR%tmp(:,:,JL,1) 
  WAV_CV_HOR%tmp(:,:,JL,2) = WAV_B_SIGMAB%tmp(:,:,JL,1)*WAV_CV_HOR%tmp(:,:,JL,2) 
  WAV_CV_HOR%tmp(:,:,JL,3) = WAV_B_SIGMAB%tmp(:,:,JL,2)*WAV_CV_HOR%tmp(:,:,JL,3) 
  WAV_CV_HOR%tmp(:,:,JL,4) = WAV_B_SIGMAB%tmp(:,:,JL,2)*WAV_CV_HOR%tmp(:,:,JL,4) 

  WAV_CV_HOR%hum(:,:,JL,1) = WAV_B_SIGMAB%hum(:,:,JL,1)*WAV_CV_HOR%hum(:,:,JL,1) 
  WAV_CV_HOR%hum(:,:,JL,2) = WAV_B_SIGMAB%hum(:,:,JL,1)*WAV_CV_HOR%hum(:,:,JL,2) 
  WAV_CV_HOR%hum(:,:,JL,3) = WAV_B_SIGMAB%hum(:,:,JL,2)*WAV_CV_HOR%hum(:,:,JL,3) 
  WAV_CV_HOR%hum(:,:,JL,4) = WAV_B_SIGMAB%hum(:,:,JL,2)*WAV_CV_HOR%hum(:,:,JL,4) 

ENDDO
IF (LWAV_SP) THEN
  WAV_CV_HOR%sp(:,:,1) = WAV_B_SIGMAB%sp(:,:,1)*WAV_CV_HOR%sp(:,:,1) 
  WAV_CV_HOR%sp(:,:,2) = WAV_B_SIGMAB%sp(:,:,1)*WAV_CV_HOR%sp(:,:,2) 
  WAV_CV_HOR%sp(:,:,3) = WAV_B_SIGMAB%sp(:,:,2)*WAV_CV_HOR%sp(:,:,3) 
  WAV_CV_HOR%sp(:,:,4) = WAV_B_SIGMAB%sp(:,:,2)*WAV_CV_HOR%sp(:,:,4) 
ENDIF

WRITE(NULOUT,*) '--------> POST-TEST: MIN MAX= ',MINVAL(WAV_CV_HOR_3D),MAXVAL(WAV_CV_HOR_3D)
IF (LWAV_SP) WRITE(NULOUT,*) '--------> POST-TEST: MIN MAX= ',MINVAL(WAV_CV_HOR_2D),MAXVAL(WAV_CV_HOR_2D)

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('EJBWAV_HCORI',1,ZHOOK_HANDLE)
END SUBROUTINE EJBWAV_HCORI
