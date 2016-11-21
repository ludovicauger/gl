MODULE YOMPPC

USE PARKIND1  ,ONLY : JPIM

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------
!*    POST PROCESSING CONTROL 

! LOPPCNT: .TRUE. if post-processing namelists are being read from files
! LRSUP  : .TRUE. if surface post-processing requested
! LRSACC : .TRUE. if accumulated fluxes are reset at post-processing time
! NO2DGG : number of 2-D gaussian grid fields requested
! M2DGGP : array containing field codes for 2-D gaussian grid fields
! NO3DGGM: number of 3-D gaussian grid fields requested
! M3DGGM : array containing field codes for 3-D gaussian grid fields
! NO3DSPM: number of spherical harmonic fields requested (model level pp.)
! M3DSPM : array containing field codes for 3-D and 2-D fields (model lev. pp.)
! NO2DGGL: number of gaussian grid fields requested (pp. in lagged mode)
! M2DGGPL: array cont. field codes for gaussian grid fields (pp. in lagged mode)
! LMOVPH : If TRUE output of physical fields for movies
!           at the present time only thermical radiation at the top
! NRSACCFRQ: if >0 accumulated fluxes are reset at this frequency
! NRSACCOFF: add to time for the NRSACCFRQ>0 option to e.g. allow reset at
!            at 0z for runs starting at 12z

INTEGER(KIND=JPIM), PARAMETER :: JPOPLEV=200
INTEGER(KIND=JPIM), PARAMETER :: JPO2DGG=155
INTEGER(KIND=JPIM), PARAMETER :: JPO3DSPM=10
INTEGER(KIND=JPIM), PARAMETER :: JPO3DGG=30

INTEGER(KIND=JPIM) :: M2DGGP(JPO2DGG)
INTEGER(KIND=JPIM) :: M3DSPM(JPO3DSPM)
INTEGER(KIND=JPIM) :: M2DGGPL(JPO2DGG)
INTEGER(KIND=JPIM) :: M3DGGM(JPO3DGG)

INTEGER(KIND=JPIM) :: NO2DGG
INTEGER(KIND=JPIM) :: NO3DSPM
INTEGER(KIND=JPIM) :: NO2DGGL
INTEGER(KIND=JPIM) :: NO3DGGM
LOGICAL :: LRSUP
LOGICAL :: LMOVPH
LOGICAL :: LOPPCNT
LOGICAL :: LRSACC
INTEGER(KIND=JPIM) :: NRSACCFRQ, NRSACCOFF
!     ------------------------------------------------------------------
END MODULE YOMPPC
