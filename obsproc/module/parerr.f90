      MODULE PARERR

      IMPLICIT NONE


!*    PARERR - OBS. ERRORS VARIOUS PARAMETERS

!        D. VASILJEVIC    ECMWF    19/09/94


!     NAME                    MEANING
!     ----                    -------
!     JPMXESLV    MAX. NO. OF ERROR STANDARD LEVELS
!     JPMXESLY    MAX. NO. OF ERROR STANDARD LAYERS
!     JPMXEARE    MAX. NO. ERROR AREAS

      INTEGER, PARAMETER :: JPMXESLV=15 
      INTEGER, PARAMETER :: JPMXESLY=14 
      INTEGER, PARAMETER :: JPMXEARE=3 

!-----------------------------------------------------------------------

      END MODULE PARERR
