MODULE YOMARG


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     ----------------------------------------------------------------

!*    Command line arguments - File frame information

!    NARGS      : Number of arguments in command line

!    Arguments to be got from command line :

!    NUCONF     : Configuration for 3D integration.
!    UTSTEP     : Time step in second
!    NUSLAG     : Semi lagrangian switch
!    NUSTOP     : Number of time step (can be given in hours)
!    NUECMWF    : Switch to discrimine the user : ECMWF or METEO-FRANCE
!    CUNMEXP    : Name of the experiment
!    LUELAM     : .TRUE. if model is LELAM

!    Information coming frome matrix file (for stretched coordinates)

!    NUTMAX     : Truncation order for tendencies
!    NUCMAX     : Maximum truncation

!    Information coming frome input file

!    NUDGL      : Number of latitudes
!    NUDLON     : Number of longitudes
!    NUFLEV     : Number of vertical levels
!    NUSMAX     : Nominal troncation
!    NUHTYP     : Type of grid (reduced or not)
!    NULOEN     : number of points on each latitude
!    NUMEN      : number of Fourier wavenumbers on each latitude
!    USTRET     : Stretching factor
!    UMUCEN     : Sine of latitude of the pole of stretching
!    ULOCEN     : Cosine of longitude of the pole of stretching
!    NUSTTYP    : Type of transformation (rotated or not)
!    NUQUAD     : Quadrature (Gauss or Lobatto)
!    UVALH      : Vertical function *A*
!    UVBH       : Vertical function *B*

!    NINDAT     : Date
!    NUDATE     : Time

!    NULIM      : Limited Area characteristics
!    UGEMU      : Horizontal geometry characteristics
!    UBETA      : map orientation characteristics

INTEGER_M, PARAMETER :: JPMXLEV=200
INTEGER_M, PARAMETER :: JPMXRW=1024
INTEGER_M, PARAMETER :: JPDGSA=0
INTEGER_M, PARAMETER :: JPDGEN=JPMXRW+1
INTEGER_M :: NULOEN((JPDGEN+1)/2)
INTEGER_M :: NUMEN((JPDGEN+1)/2)
INTEGER_M :: NULIM(8)
INTEGER_M:: NUCONF=-1
INTEGER_M:: NUSTOP=-9
INTEGER_M:: NUECMWF=-1
INTEGER_M:: NUSLAG=-1
INTEGER_M:: NARGS=0
CHARACTER*4:: CUNMEXP='-9'
LOGICAL:: LUELAM=.FALSE.
REAL_B :: UVALH(0:JPMXLEV)
REAL_B :: UVBH(0:JPMXLEV)
REAL_B :: UGEMU((JPDGEN+1)/2)
REAL_B:: UTSTEP=-9._JPRB

INTEGER_M :: NUTMAX
INTEGER_M :: NUCMAX
INTEGER_M :: NUDGL
INTEGER_M :: NUDLON
INTEGER_M :: NUFLEV
INTEGER_M :: NUSMAX
INTEGER_M :: NUHTYP
INTEGER_M :: NUSTTYP
INTEGER_M :: NUQUAD
INTEGER_M :: NUDATE
INTEGER_M :: NUSSSS
REAL_B :: USTRET
REAL_B :: UMUCEN
REAL_B :: ULOCEN
REAL_B :: UBETA
!     ------------------------------------------------------------------
END MODULE YOMARG
