MODULE YOMLEG


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------
!*    Description of Legendre polynomials

! RW          : weights of the gaussian quadrature
! RMU         : mu              sin(theta)
! R1MU2       : 1.-MU*MU        cos(theta)**2
! R1MUI       : 1./R1MU2      1/cos(theta)**2
! R1MUA       : 1./R1MU2/RA   1/(a*cos(theta)**2)
! RSQM2       : SQRT(R1MU2)     cos(theta)
! R1QM2       : 1./SQRT(R1MU2) 1/cos(theta)
! RACTHE      : 1./SQRT(R1MU2) 1/(a*cos(theta))
! RLATIG      : arcsin(mu)      theta  GLOBAL VIEW
! RLATI       : arcsin(mu)      theta
! RIPI0       : bi-cubic interpolation coefficients
! RIPI1       : bi-cubic interpolation coefficients
! RIPI2       : bi-cubic interpolation coefficients

REAL_B,ALLOCATABLE:: RW(:)
REAL_B,ALLOCATABLE:: RMU(:)
REAL_B,ALLOCATABLE:: R1MU2(:)
REAL_B,ALLOCATABLE:: R1MUI(:)
REAL_B,ALLOCATABLE:: R1MUA(:)
REAL_B,ALLOCATABLE:: RSQM2(:)
REAL_B,ALLOCATABLE:: R1QM2(:)
REAL_B,ALLOCATABLE:: RACTHE(:)
REAL_B,ALLOCATABLE:: RLATIG(:)
REAL_B,ALLOCATABLE:: RLATI(:)
REAL_B,ALLOCATABLE:: RIPI0(:)
REAL_B,ALLOCATABLE:: RIPI1(:)
REAL_B,ALLOCATABLE:: RIPI2(:)

END MODULE YOMLEG
