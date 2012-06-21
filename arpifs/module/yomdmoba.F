      MODULE YOMDMOBA

      IMPLICIT NONE

!*
!      YOMDMOBA (lat,lon) CORNERS OF OBS AREA

!        D. PARADIS   METEO-FRANCE     10/11/97


!     NAME       TYPE     MEANING
!     ----       ----     -------
!    ROBLATNW      REAL     North-West latitude of the obs area associated
!                           to each proc, for a time-slot.
!    ROBLONNW      REAL     North-West longitude
!    ROBLATSE      REAL     South-East latitude
!    ROBLONSE      REAL     South-East longitude
! all these arrays will be dimensioned at (NPROC,NACTIM).


      REAL    , ALLOCATABLE :: ROBLATNW(:,:), ROBLONNW(:,:)
      REAL    , ALLOCATABLE :: ROBLATSE(:,:), ROBLONSE(:,:)

!     ------------------------------------------------------------------

      END MODULE YOMDMOBA
