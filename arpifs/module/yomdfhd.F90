MODULE YOMDFHD


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

! DEFAULT VARIABLES FOR FOURIER SPACE HORIZONTAL DIFFUSION.
!
! REXPKDX= Exponent describing the dependance of the horizontal diffusion
!          on the grid size.  ==> K ~ (Delta X)**XEXPKDX
!
! REXPQG = Tuning exponent to approximate the horizontal diffusion coefficient
!          used in a quadratic grid to be used in a linear grid.
!
! ROOFRP = roof reference pressure.
!
REAL_B :: REXPKDX
REAL_B :: REXPQG
REAL_B :: ROOFRP

END MODULE YOMDFHD

