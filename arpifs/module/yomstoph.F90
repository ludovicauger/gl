MODULE YOMSTOPH


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     ------------------------------------------------------

!*    control parameters for stochastic physics

!      Variables for stochastic physics

!      NFRSTOPH   : time frequency (number of time steps) between
!                   each random number generation
!      NSTOCPHY   : =1 if LSTOPH, otherwise =0
!      AMAGSTOPH  : magnitude of stochastic diabatic perturbation
!      ADLATSTOPH : latitudinal size of the box of grid points with the
!                   same random number (in degrees)
!      ADLONSTOPH : longitudinal size of the box of grid points with the
!                   same random number (in degrees)
!      LSTOPH     : .T. to add stochastic diabatic tendencies
!      RSTOPHx    : matrix of random numbers for variables x=U,V,T,Q

!      LFORCENL   : add perturbations to model tendencies during forecast
!                   period NFORCESTART and NFORCEEND (in hours)

REAL_B,ALLOCATABLE:: RSTOPHU(:)
REAL_B,ALLOCATABLE:: RSTOPHV(:)
REAL_B,ALLOCATABLE:: RSTOPHT(:)
REAL_B,ALLOCATABLE:: RSTOPHQ(:)

INTEGER_M :: NFRSTOPH
INTEGER_M :: NSTOCPHY
INTEGER_M :: NFORCESTART
INTEGER_M :: NFORCEEND

REAL_B :: AMAGSTOPH
REAL_B :: ADLATSTOPH
REAL_B :: ADLONSTOPH

LOGICAL LSTOPH
LOGICAL LFORCENL

END MODULE YOMSTOPH
