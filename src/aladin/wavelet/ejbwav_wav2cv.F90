SUBROUTINE EJBWAV_WAV2CV(PCV,KDIM)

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
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMLUN    ,ONLY : NULOUT
USE YOMDIM    ,ONLY : NFLEVG
USE YEMWAVELET, ONLY: WAV_CV_VER, NWAVDIMY, NWAVLATS

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KDIM
REAL(KIND=JPRB)   ,INTENT(INOUT)    :: PCV(KDIM) 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: II,JX,JY,JL,JJ
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

!#include "abor1.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('EJBWAV_WAV2CV',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

WRITE(NULOUT,*) '---- EJBWAV_WAV2CV : inject wavelet coefficients into control vector'
! 2D fields
! ---------

! only surface pressure.
! this is stored in the same array as temperature
! in the vertical stratification.

II=0
DO jx=1,NWAVLATS
  DO jy=1,NWAVDIMY
    DO jj=1,4
      ii=ii+1
      PCV(ii)=WAV_CV_VER%tmpsp(NFLEVG+1,jx,jy,jj)
    ENDDO
  ENDDO
ENDDO

! 3D fields
! ---------
! vorticity
DO jx=1,NWAVLATS
  DO jy=1,NWAVDIMY
    DO jl=1,NFLEVG
      DO jj=1,4
        ii=ii+1
        PCV(ii)=WAV_CV_VER%vor(jl,jx,jy,jj)
      ENDDO    
    ENDDO
  ENDDO
ENDDO

! divergence
DO jx=1,NWAVLATS
  DO jy=1,NWAVDIMY
    DO jl=1,NFLEVG
      DO jj=1,4
        ii=ii+1
        PCV(ii)=WAV_CV_VER%div(jl,jx,jy,jj)
      ENDDO    
    ENDDO
  ENDDO
ENDDO

! temperature
DO jx=1,NWAVLATS
  DO jy=1,NWAVDIMY
    DO jl=1,NFLEVG
      DO jj=1,4
        ii=ii+1
        PCV(ii)=WAV_CV_VER%tmpsp(jl,jx,jy,jj)
      ENDDO    
    ENDDO
  ENDDO
ENDDO

! humidity
DO jx=1,NWAVLATS
  DO jy=1,NWAVDIMY
    DO jl=1,NFLEVG
      DO jj=1,4
        ii=ii+1
        PCV(ii)=WAV_CV_VER%hum(jl,jx,jy,jj)
      ENDDO    
    ENDDO
  ENDDO
ENDDO
WRITE(NULOUT,*)'--------> CHECK: COUNT, LENGTH',II,KDIM
WRITE(NULOUT,*)'--------> CHECK: MIN MAX:',MINVAL(PCV),MAXVAL(PCV)

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('EJBWAV_WAV2CV',1,ZHOOK_HANDLE)
END SUBROUTINE EJBWAV_WAV2CV
