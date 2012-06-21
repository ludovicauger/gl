      MODULE PARCLI

      IMPLICIT NONE
      SAVE

!------------------------------------------------------------------------------
!     JPNAV : Number of latitude of the NAVY grid.
!     JPPOCP: Number of latitude of the NAVY grid in polar caps.
!     JPAUT : Number of latitude of the N108 grids.
!     JPNMOI: Number of months to be processed.
!     JPNFIN: Number of fixed fields in the *NAVY* data
!     JPNFIS: Number of fixed fields in the *N108* data
!     JPNMOS: Number of monthly fields in the *N108* data
!     JPNFIF: Number of fixed fields in the final data
!     JPNMOF: Number of monthly fields in the final data
!     JPNFCS: Number of fixed fields in the *N108* data which are indifferent
!             to the land/sea distribution
!     JPNFCF: Number of fixed fields in the final data which are indifferent
!             to the land/sea distribution
!     PPTSHT: Shift (in radians) of the deep yearly temperature wave.
!     PPWSHT: Shift (in radians) of the deep yearly water content wave.
!     JPLDAT: Dimension of the array *IDATEF*.

      INTEGER, PARAMETER :: JPNAV=1080 
      INTEGER, PARAMETER :: JPPOCP=120 
      INTEGER, PARAMETER :: JPAUT=216 
      INTEGER, PARAMETER :: JPINT=2*JPAUT+4 
      INTEGER, PARAMETER :: JPJNT=JPAUT+4 
      INTEGER, PARAMETER :: JPNFIN=7 
      INTEGER, PARAMETER :: JPNFIS=13 
      INTEGER, PARAMETER :: JPNMOS=5 
      INTEGER, PARAMETER :: JPNFIF=11 
      INTEGER, PARAMETER :: JPNMOF=7 
      INTEGER, PARAMETER :: JPNMOI=12 
      INTEGER, PARAMETER :: JPNFCS=7 
      INTEGER, PARAMETER :: JPNFCF=5 
      REAL   , PARAMETER :: PPTSHT=0.0786 
      REAL   , PARAMETER :: PPWSHT=0.1969 
      INTEGER, PARAMETER :: JPLDAT=11 

      END MODULE PARCLI
