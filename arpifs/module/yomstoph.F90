MODULE YOMSTOPH

USE PARKIND1  ,ONLY : JPIM     ,JPRB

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

REAL(KIND=JPRB),ALLOCATABLE:: RSTOPHU(:)
REAL(KIND=JPRB),ALLOCATABLE:: RSTOPHV(:)
REAL(KIND=JPRB),ALLOCATABLE:: RSTOPHT(:)
REAL(KIND=JPRB),ALLOCATABLE:: RSTOPHQ(:)

INTEGER(KIND=JPIM) :: NFRSTOPH
INTEGER(KIND=JPIM) :: NSTOCPHY
INTEGER(KIND=JPIM) :: NFORCESTART
INTEGER(KIND=JPIM) :: NFORCEEND

REAL(KIND=JPRB) :: AMAGSTOPH
REAL(KIND=JPRB) :: ADLATSTOPH
REAL(KIND=JPRB) :: ADLONSTOPH

LOGICAL :: LSTOPH
LOGICAL :: LFORCENL

END MODULE YOMSTOPH
