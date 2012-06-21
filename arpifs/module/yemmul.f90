MODULE YEMMUL


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Multi-tasking control


!     NFFTDME (0;NMSMAX,2) : This array describes the way the meridional
!               wavenumbers are grouped for the multitasking.
!               1 ---> MMIN
!               2 ---> MMAX

!               Each processor will then find in this array the starting
!            wavenumber and the final wavenumber for a given
!            elementary subtask. The dimensioning of this array is such
!            because it is the maximum possible corresponding to
!            MMIN=MMAX for each wavenumber
!     NFFTIME (0:NMSMAX,2)     : same as before but for the inverse FFT's
!     NSPCE   (0:NMSMAX,2)     : This array describe the way the meridional
!                               wavenumbers are grouped for multitasking
!                               of the spectral calculation of ALADIN

!     NMAIMURE : The length of the packeting for inverse meridional FFT
!     NMADMUE  : The length of the packeting for direct  meridional FFT
!     NMSPCE   : The length of the packeting for spectral calculations



!AB   INTEGER NFFTIME(0:NMSMAX,2)
!AB   INTEGER NFFTDME(0:NMSMAX,2)
!AB   INTEGER NSPCE  (0:NMSMAX,2)
INTEGER_M,ALLOCATABLE:: NFFTIME(:,:)
INTEGER_M,ALLOCATABLE:: NFFTDME(:,:)
INTEGER_M,ALLOCATABLE:: NSPCE(:,:)

!     NCFTIE : in the previous array, active from 0     to NCFTIE
!     NCFTDE : ------------------------------------------- NCFTDE
!     NCSPE  : ------------------------------------------- NCSPE
!     NEWRMX : the maximum of those coefficients which are packed in
!              one task for ESPC

INTEGER_M :: NMAIMUE
INTEGER_M :: NMADMUE
INTEGER_M :: NMSPCE
INTEGER_M :: NCFTIE
INTEGER_M :: NCFTDE
INTEGER_M :: NCSPE
INTEGER_M :: NEWRMX


!AB   POINTER (MFFTIME,NFFTIME)
!AB      POINTER (MFFTDME,NFFTDME)
!AB   POINTER (MSPCE  ,NSPCE  )



!     ------------------------------------------------------------------
END MODULE YEMMUL
