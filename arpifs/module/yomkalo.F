      MODULE YOMKALO

      IMPLICIT NONE
      SAVE

!     ------------------------------------------------------------------
!*     YOMKALO
!     Author : F.Bouttier at GMAP 03 nov 1992


!     Interface between the Kalman Filter and Interpolation routines
!       COBS,COBSLAG,OBSV used to build the adjoint interpolator

!       NKALO = index of observation selected in ROBSAR(MOBPNT(.))
!       (to be extended in the vertical for baroclinic EKF using OBSV)

!------------------------------------------------------------------------
      INTEGER NKALO 

!------------------------------------------------------------------------
      END MODULE YOMKALO
