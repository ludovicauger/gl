      MODULE YOMCT2

      IMPLICIT NONE
      SAVE

!     ------------------------------------------------------------------

!*    Control variables for the model - changed at level 2 during ex.

! NSTAR2  : first timestep of model
! NSTOP2  : last timestep of model
! NSTP    : length of an elementary covariance transport (Kalman filter)

      INTEGER NSTAR2 
      INTEGER NSTOP2 
      INTEGER NSTP 

!     ------------------------------------------------------------------
      END MODULE YOMCT2
