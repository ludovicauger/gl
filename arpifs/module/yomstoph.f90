      MODULE YOMSTOPH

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

      REAL,ALLOCATABLE:: RSTOPHU(:)
      REAL,ALLOCATABLE:: RSTOPHV(:)
      REAL,ALLOCATABLE:: RSTOPHT(:)
      REAL,ALLOCATABLE:: RSTOPHQ(:)

      INTEGER NFRSTOPH
      INTEGER NSTOCPHY

      REAL AMAGSTOPH
      REAL ADLATSTOPH
      REAL ADLONSTOPH

      LOGICAL LSTOPH

      END MODULE YOMSTOPH
