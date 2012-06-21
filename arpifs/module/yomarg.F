      MODULE YOMARG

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

      INTEGER, PARAMETER :: JPMXLEV=200 
      INTEGER, PARAMETER :: JPMXRW=640 
      INTEGER, PARAMETER :: JPDGSA=0 
      INTEGER, PARAMETER :: JPDGEN=JPMXRW+1 
      INTEGER NULOEN((JPDGEN+1)/2) 
      INTEGER NUMEN((JPDGEN+1)/2) 
      INTEGER NULIM(8) 
      INTEGER:: NUCONF=-1 
      INTEGER:: NUSTOP=-9 
      INTEGER:: NUECMWF=-1 
      INTEGER:: NUSLAG=-1 
      INTEGER:: NARGS=0 
      CHARACTER*4:: CUNMEXP='-9' 
      LOGICAL:: LUELAM=.FALSE. 
      REAL UVALH(0:JPMXLEV) 
      REAL UVBH(0:JPMXLEV) 
      REAL UGEMU((JPDGEN+1)/2) 
      REAL:: UTSTEP=-9. 

      INTEGER NUTMAX 
      INTEGER NUCMAX 
      INTEGER NUDGL 
      INTEGER NUDLON 
      INTEGER NUFLEV 
      INTEGER NUSMAX 
      INTEGER NUHTYP 
      INTEGER NUSTTYP 
      INTEGER NUQUAD 
      INTEGER NUDATE 
      INTEGER NUSSSS 
      REAL USTRET 
      REAL UMUCEN 
      REAL ULOCEN 
      REAL UBETA 
!     ------------------------------------------------------------------
      END MODULE YOMARG
