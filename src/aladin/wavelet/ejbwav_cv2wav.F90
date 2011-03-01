SUBROUTINE EJBWAV_CV2WAV(PCV,KDIM)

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
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMLUN    ,ONLY : NULOUT
USE YOMDIM    ,ONLY : NFLEVG
USE YEMWAVELET, ONLY: WAV_CV_VER, NWAVDIMY, NWAVLATS

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KDIM
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCV(KDIM) 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: ii,jx,jy,jl,jj
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
!#include "abor1.intfb.h"
!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('EJBWAV_CV2WAV',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

WRITE(NULOUT,*) '---- EJBWAV_CV2WAV: inject control vector into wavelet structure'

! 2D fields (ONLY SURFACE PRESSURE !)
! ---------
II=0
DO jx=1,NWAVLATS
  DO jy=1,NWAVDIMY
    DO jj=1,4
      ii=ii+1
      WAV_CV_VER%tmpsp(NFLEVG+1,jx,jy,jj)=PCV(ii)
    ENDDO
  ENDDO
ENDDO

! 3D fields
! ---------
DO jx=1,NWAVLATS
  DO jy=1,NWAVDIMY
    DO jl=1,NFLEVG
      DO jj=1,4
        ii=ii+1
        WAV_CV_VER%vor(jl,jx,jy,jj)=PCV(ii)
      ENDDO    
    ENDDO
  ENDDO
ENDDO

DO jx=1,NWAVLATS
  DO jy=1,NWAVDIMY
    DO jl=1,NFLEVG
      DO jj=1,4
        ii=ii+1
        WAV_CV_VER%div(jl,jx,jy,jj)=PCV(ii)
      ENDDO    
    ENDDO
  ENDDO
ENDDO

DO jx=1,NWAVLATS
  DO jy=1,NWAVDIMY
    DO jl=1,NFLEVG
      DO jj=1,4
        ii=ii+1
        WAV_CV_VER%tmpsp(jl,jx,jy,jj)=PCV(ii)
      ENDDO    
    ENDDO
  ENDDO
ENDDO

DO jx=1,NWAVLATS
  DO jy=1,NWAVDIMY
    DO jl=1,NFLEVG
      DO jj=1,4
        ii=ii+1
        WAV_CV_VER%hum(jl,jx,jy,jj)=PCV(ii)
      ENDDO    
    ENDDO
  ENDDO
ENDDO

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('EJBWAV_CV2WAV',1,ZHOOK_HANDLE)
END SUBROUTINE EJBWAV_CV2WAV
