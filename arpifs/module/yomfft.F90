MODULE YOMFFT


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Constant arrays needed by FFT

REAL_B,ALLOCATABLE:: TRIGS(:,:)
INTEGER_M,ALLOCATABLE:: NFAX(:,:)

!  NFFTW : used for performing the fft's on lots of size NFFTW
! if NFFTCR=2

INTEGER_M :: NFFTW
INTEGER_M :: NMAIMU
INTEGER_M :: NMADMU




!     ------------------------------------------------------------------
END MODULE YOMFFT
