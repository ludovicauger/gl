      MODULE YOMFFT

      IMPLICIT NONE
      SAVE

!     ------------------------------------------------------------------

!*    Constant arrays needed by FFT

      REAL,ALLOCATABLE:: TRIGS(:,:) 
      INTEGER,ALLOCATABLE:: NFAX(:,:) 

!  NFFTW : used for performing the fft's on lots of size NFFTW
! if NFFTCR=2

      INTEGER NFFTW 
      INTEGER NMAIMU 
      INTEGER NMADMU 




!     ------------------------------------------------------------------
      END MODULE YOMFFT
