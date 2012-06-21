MODULE YEMMPVAR

#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!  ---------------------------------------------------------------------
!  C. Fischer : 99-06-11

!* store extra setup to perform distributed work along the efficient
!* wavenumber kstar in aladin 3d-var

!  NEPROCN: number of the processor which possesses global kstar
!  NUEMP  : number of kstars treated in this processor
!  MYENS  : array containing those kstars (in 0:nsmax) treated in this proc
!  NUEMPP : array containing the number of kstars treated proc by proc
!  NEALLNS: array containing in a row the values of kstars proc by proc
!  NEPTRNS: pointer into neallns

INTEGER_M, ALLOCATABLE :: NEPROCN(:)
INTEGER_M :: NUEMP
INTEGER_M, ALLOCATABLE :: MYENS(:)
INTEGER_M, ALLOCATABLE :: NUEMPP(:)
INTEGER_M, ALLOCATABLE :: NEALLNS(:)
INTEGER_M, ALLOCATABLE :: NEPTRNS(:)

!  ---------------------------------------------------------------------
END MODULE YEMMPVAR

