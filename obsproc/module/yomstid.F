      MODULE YOMSTID

      IMPLICIT NONE


!*     YOMSTID - SATELLITE ID's

!        D. VASILJEVIC   ECMWF     15/09/94


!     NOAA SATELLITE

!     NAME        TYPE                   MEANING
!     ----        ----                   -------
!     NNOAA10T      I       NOAA10 TOVS
!     CNOAA10T      C       NOAA10 TOVS
!     NNOAA10S      I       NOAA10 SATEM
!     CNOAA10S      C       NOAA10 SATEM
!     NNOAA11T      I       NOAA11 TOVS
!     CNOAA11T      C       NOAA11 TOVS
!     NNOAA11S      I       NOAA11 SATEM
!     CNOAA11S      C       NOAA11 SATEM
!     NNOAA12T      I       NOAA12 TOVS
!     CNOAA12T      C       NOAA12 TOVS
!     NNOAA12S      I       NOAA12 SATEM
!     CNOAA12S      C       NOAA12 SATEM
!     NNOAA14T      I       NOAA14 TOVS
!     CNOAA14T      C       NOAA14 TOVS
!     NNOAA14S      I       NOAA14 SATEM
!     CNOAA14S      C       NOAA14 SATEM

!     DMSP SATELLITE

!     NAME        TYPE                   MEANING
!     ----        ----                   -------
!     NNDMSP8       I       DMSP8
!     CCDMSP8       C       DMSP8
!     NNDMSP9       I       DMSP9
!     CCDMSP9       C       DMSP9
!     NNDMSP10      I       DMSP10
!     CCDMSP10      C       DMSP10
!     NNDMSP11      I       DMSP11
!     CCDMSP11      C       DMSP11
!     NNDMSP12      I       DMSP12
!     CCDMSP12      C       DMSP12
!     NNDMSP14      I       DMSP14
!     CCDMSP14      C       DMSP14

      INTEGER NNOAA10T 
      INTEGER NNOAA10S 
      INTEGER NNOAA11T 
      INTEGER NNOAA11S 
      INTEGER NNOAA12T 
      INTEGER NNOAA12S 
      INTEGER NNOAA14T 
      INTEGER NNOAA14S 
      INTEGER NNDMSP8 
      INTEGER NNDMSP9 
      INTEGER NNDMSP10 
      INTEGER NNDMSP11 
      INTEGER NNDMSP12 
      INTEGER NNDMSP14 


!-----------------------------------------------------------------------

      CHARACTER*8 CNOAA10T 
      CHARACTER*8 CNOAA10S 
      CHARACTER*8 CNOAA11T 
      CHARACTER*8 CNOAA11S 
      CHARACTER*8 CNOAA12T 
      CHARACTER*8 CNOAA12S 
      CHARACTER*8 CNOAA14T 
      CHARACTER*8 CNOAA14S 
      CHARACTER*8 CCDMSP8 
      CHARACTER*8 CCDMSP9 
      CHARACTER*8 CCDMSP10 
      CHARACTER*8 CCDMSP11 
      CHARACTER*8 CCDMSP12 
      CHARACTER*8 CCDMSP14 


!-----------------------------------------------------------------------

      END MODULE YOMSTID
