      MODULE PARDIM

      IMPLICIT NONE
      SAVE

!     ------------------------------------------------------------------


!     JPMXLE : MAXIMUM NUMBER OF LEVELS
!     JPMXGL : MAXIMUM NUMBER OF GAUSSIAN LATITUDES 

!     JPCSS : MAXIMUM NUMBER OF LEVELS IN SOIL         

!     JPFPPYX : Maximum number of fields in catalogue cilipdy

!     JPNULNAM : Fortran unit number used for namelist reading

      INTEGER, PARAMETER :: JPMXLE=200 
      INTEGER, PARAMETER :: JPMXGL=1001 
      INTEGER, PARAMETER :: JPCSS=5 
      INTEGER, PARAMETER :: JPFPPYX=17 
      INTEGER, PARAMETER :: JPNULNAM=4 

      INTEGER, PARAMETER :: JPCOMTIM=20 
!     ------------------------------------------------------------------
      END MODULE PARDIM
