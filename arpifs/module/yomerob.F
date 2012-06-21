      MODULE YOMEROB

      USE PARDIMO

      USE PAREROB

      IMPLICIT NONE
      SAVE

!*
!     /YOMEROB/  D. VASILJEVIC  91/03/05

!     VARIABLES AND ARRAYS FOR OBS. ERROR CORRELATION


!     VARIABLE     / TYPE /               MEANING
!     --------       ----                 ------
!     RCZR   ( 8)     R          COEFFICIENTS
!     RCXR   ( 8)     R          COEFFICIENTS
!     RCZRCOR( 2)     R
!     NRZPAR (10)     I
!     NRZVAR          I
!*

      INTEGER NRZPAR(JPRZPAR) 
      REAL RCZR(JPCZR) 
      REAL RCXR(JPCZR) 
      REAL RCZRCOR(JPCZRCOR) 
      INTEGER NRZVAR 
      INTEGER NCZR 
      INTEGER NCXR 
      INTEGER NMXXENT 
      INTEGER NZA1 
      INTEGER NZA2 


!     ------------------------------------------------------------------

      END MODULE YOMEROB
