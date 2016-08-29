!**** *MOD_KFGRID* - KALMAN FILTER GRID DERIVED TYPE

!     Author.
!     -------
!        Blazej KRZEMINSKI  *ECMWF*

!     Modifications.
!     --------------
!        Original : 08-02-10
!
!     ------------------------------------------------------------------


MODULE MOD_KFGRID

USE PARKIND1, ONLY: JPIM, JPRB

IMPLICIT NONE

SAVE

TYPE KFGRID_TYPE
  INTEGER (KIND=JPIM)  :: NX       ! width  (longitude)
  INTEGER (KIND=JPIM)  :: NY       ! height (latitude)
  REAL (KIND=JPRB)     :: MINY     !
  REAL (KIND=JPRB)     :: MINX     !
  REAL (KIND=JPRB)     :: MAXY     !
  REAL (KIND=JPRB)     :: MAXX     !
  REAL (KIND=JPRB)     :: DY       ! resolution
  REAL (KIND=JPRB)     :: DX       ! resolution
  INTEGER (KIND=JPIM)  :: N        ! dimension of the state space
  INTEGER (KIND=JPIM)  :: M        ! dimension of the measurement space
  !tunable matrices
  REAL (KIND=JPRB), DIMENSION(:,:), POINTER    :: R   ! measurement error covariance (M,M)
  REAL (KIND=JPRB), DIMENSION(:,:), POINTER    :: Q   ! system noise (N,N)
  REAL (KIND=JPRB), DIMENSION(:,:), POINTER    :: Q0  ! system noise for cold start (N,N)
  !atlas of model state vectors
  REAL (KIND=JPRB), DIMENSION(:,:,:),  POINTER :: X   ! atlas of state vectors (NX,NY,N)
  REAL (KIND=JPRB), DIMENSION(:,:,:,:),POINTER :: P   ! atlas of error covariances (NX,NY,N,N)
  !number of observations processed so far for each gridpoint
  INTEGER (KIND=JPIM), DIMENSION(:,:), POINTER :: NOBS
  REAL (KIND=JPRB), DIMENSION(:,:), POINTER    :: QSIT  ! Situation-dependent Q (NX,NY) 
  REAL (KIND=JPRB), DIMENSION(:,:), POINTER    :: DEPSUM ! Sum of departures (NX,NY)
  INTEGER (KIND=JPIM), DIMENSION(:,:), POINTER :: NSUM   ! Number of observations (NX,NY)
END TYPE


INTEGER (KIND=JPIM) :: KFGRID_READ_UNIT   =  1
INTEGER (KIND=JPIM) :: KFGRID_WRITE_UNIT  =  2
LOGICAL             :: KFGRID_USE_MPL     = .FALSE.
INTEGER (KIND=JPIM) :: KFGRID_MYPROC      =  1

END MODULE
