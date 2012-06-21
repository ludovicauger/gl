MODULE YOMPPC


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------
!*    POST PROCESSING CONTROL 

! LOPPCNT: .TRUE. if post-processing namelists are being read from files
! LRPLP  : .TRUE. if pressure level post-processing requested
! LRMLP  : .TRUE. if model level post-processing requested
! LRSUP  : .TRUE. if surface post-processing requested
! LRSACC : .TRUE. if accumulated fluxes are reset at post-processing time
! LMSLP  : .TRUE. if mean sea level pressure is requested
! NO3DSP : number of spherical harmonic fields requested (pres.lev. pp.)
! M3DSPP : array containing field codes for 3-D and 2-D fields (pres.lev.pp.)
! NO2DGG : number of 2-D gaussian grid fields requested
! M2DGGP : array containing field codes for 2-D gaussian grid fields
! NO3DGGP: number of 3-D gaussian grid fields requested(pres.lev.pp.)
! M3DGGP : array containing field codes for 3-D gaussian grid fields
! NO3DGGM: number of 3-D gaussian grid fields requested
! M3DGGM : array containing field codes for 3-D gaussian grid fields
! NO3DGGEX: number of 3-D gaussian grid extra fields requested
! M3DGGEX: array containing field codes for 3-D gaussian extra fields
! NOPLEV : number of pressure levels
! NOGGLEV: number of levels for 3-D gaussian grid fields
! MGGLEV : level-list for 3-D gaussian grid fields 
! MPLEV  : array containing pressure levels (in Pascal)
! NSMAXO : triangular truncation for for post-processing output
! NO3DSPM: number of spherical harmonic fields requested (model level pp.)
! M3DSPM : array containing field codes for 3-D and 2-D fields (model lev. pp.)
! NO2DGGL: number of gaussian grid fields requested (pp. in lagged mode)
! M2DGGPL: array cont. field codes for gaussian grid fields (pp. in lagged mode)
! LMOVIE : If TRUE, grid point post-processing output instead of FA
!          or FDB on unit NPPPSH, for animation.
! LMOVPH : If TRUE output of physical fields for movies
!           at the present time only thermical radiation at the top

INTEGER_M, PARAMETER :: JPO3DSP=30
INTEGER_M, PARAMETER :: JPOPLEV=200
INTEGER_M, PARAMETER :: JPO2DGG=90
INTEGER_M, PARAMETER :: JPO3DSPM=10
INTEGER_M, PARAMETER :: JPO3DGG=30
INTEGER_M, PARAMETER :: JPOGGLEV=200

INTEGER_M :: M3DSPP(JPO3DSP)
INTEGER_M :: MPLEV(JPOPLEV)
INTEGER_M :: M2DGGP(JPO2DGG)
INTEGER_M :: M3DSPM(JPO3DSPM)
INTEGER_M :: M2DGGPL(JPO2DGG)
INTEGER_M :: MGGLEV(JPOGGLEV)
INTEGER_M :: M3DGGP(JPO3DGG)
INTEGER_M :: M3DGGM(JPO3DGG)
INTEGER_M :: M3DGGEX(JPO3DGG)

INTEGER_M :: NO3DSP
INTEGER_M :: NOPLEV
INTEGER_M :: NO2DGG
INTEGER_M :: NO3DSPM
INTEGER_M :: NO2DGGL
INTEGER_M :: NO3DGGP
INTEGER_M :: NOGGLEV
INTEGER_M :: NO3DGGM
INTEGER_M :: NO3DGGEX
LOGICAL LRPLP
LOGICAL LRMLP
LOGICAL LRSUP
LOGICAL LMSLP
LOGICAL LMOVIE
LOGICAL LMOVPH
LOGICAL LOPPCNT
LOGICAL LRSACC
!     ------------------------------------------------------------------
END MODULE YOMPPC
