MODULE YOMLEG


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------
!*    Description of Legendre polynomials

! LRELEG: .TRUE., Legendre Polynomials read on file
! LWRLEG: .TRUE., Legendre Polynomials written on file

! RW(NDGL)           : weights of the gaussian quadrature
! RMU(NDGSA:NDGEN)   : mu              sin(theta)
! R1MU2(NDGSA:NDGEN) : 1.-MU*MU        cos(theta)**2
! R1MUI(NDGSA:NDGEN) : 1./R1MU2      1/cos(theta)**2
! R1MUA(NDGSA:NDGEN) : 1./R1MU2/RA   1/(a*cos(theta)**2)
! RSQM2(NDGSA:NDGEN) : SQRT(R1MU2)     cos(theta)
! R1QM2(NDGSA:NDGEN) : 1./SQRT(R1MU2) 1/cos(theta)
! RACTHE(NDGSA:NDGEN): 1./SQRT(R1MU2) 1/(a*cos(theta))
! RLATIG(NDGSA:NDGEN): arcsin(mu)      theta  GLOBAL VIEW
! RLATI(NDGSAL-NSLWIDE:NDGENL+NSLWIDE) : arcsin(mu)      theta
! RIPI0(NDGSAL-NSLWIDE:NDGENL+NSLWIDE) : bi-cubic interpolation coefficients
! RIPI1(NDGSAL-NSLWIDE:NDGENL+NSLWIDE) : bi-cubic interpolation coefficients
! RIPI2(NDGSAL-NSLWIDE:NDGENL+NSLWIDE) : bi-cubic interpolation coefficients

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
LOGICAL LRELEG
LOGICAL LWRLEG

!      YOMLEG





!     ------------------------------------------------------------------
END MODULE YOMLEG
