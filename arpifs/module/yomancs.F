      MODULE YOMANCS

      IMPLICIT NONE
      SAVE

!*
!      YOMANCS - ANALYSIS NUMERICAL CONSTANTS
!                     DEFINED IN SUBROUTINE SUANCT

!        D. VASILJEVIC     ECMWF    06/03/1990


!     ANALYSIS NUMERICAL CONSTANTS
!     VARIABLE / TYPE /                   MEANING                      /
!     --------   ----                     -------
!      NMDI       I      MISSING INDICATOR (INTEGER)
!      RMDI       I      MISSING INDICATOR (REAL)
!      MBLOLN     I      BLOCK LENGTH FOR DIRECT ACCESS FILE
!      NOBTIS     I      NO. OF BITS IN A WORD
!      RADIANS    R      RADIANS
!      RDEGREES   R      DEGREES
!      EPSMAC     R      MACHINE PRECISION
!      RSQRT2PI   R      SQRT(2*PI), USED IN VARIOATIONAL QC

      INTEGER NMDI 
      INTEGER MBLOLN 
      INTEGER NOBITS 
      REAL RMDI 
      REAL RADIANS 
      REAL RDEGREES 
      REAL EPSMAC 
      REAL RSQRT2PI 

!     ------------------------------------------------------------------

      END MODULE YOMANCS
