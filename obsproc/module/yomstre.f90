      MODULE YOMSTRE

      IMPLICIT NONE


!*     YOMSTID - SATELLITE ID's

!        D. VASILJEVIC   ECMWF     15/09/94


!     INPUT (BUFR) RETRIEVAL CODES

!     NAME        TYPE                   MEANING
!     ----        ----                   -------
!     RCLEAR        R       CLEAR
!     RPCLOU        R       PARTLY CLOUDY
!     RCLOUD        R       CLOUDY

!     OUTPUT (CMA) RETRIEVAL CODES

!     NAME        TYPE                   MEANING
!     ----        ----                   -------
!     NCLEAR        I       CLEAR
!     NPCLOU        I       PARTLY CLOUDY
!     NCLOUD        I       CLOUDY

      REAL RCLEAR 
      REAL RPCLOU 
      REAL RCLOUD 

!-----------------------------------------------------------------------

      INTEGER NCLEAR 
      INTEGER NPCLOU 
      INTEGER NCLOUD 

!-----------------------------------------------------------------------

      END MODULE YOMSTRE
