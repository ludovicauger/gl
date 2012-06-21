      MODULE YOMEROB

      USE PARDIMO

      USE PAREROB

      IMPLICIT NONE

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
      INTEGER NFCOMA(JPMXYENT,JPMXXENT,JPNOTP) 
!    1 NRZPAR (10)

      REAL RCZR(JPCZR) 
      REAL RCXR(JPCZR) 
      REAL RCZRCOR(JPCZRCOR) 
!    1 RCZR   ( 8),RCXR   ( 8),RCZRCOR( 2)
      INTEGER NRZVAR 
      INTEGER NNRZPAR 
      INTEGER NCZR 
      INTEGER NCXR 
      INTEGER NCZRCOR 
      INTEGER NMXXENT 
      INTEGER NMXYENT 
      INTEGER NWINDE 
      INTEGER NUENTR 
      INTEGER NVENTR 
      INTEGER NMASHE 
      INTEGER NTENTR 
      INTEGER NHENTR 
      INTEGER NZENTR 
      INTEGER NCLOUE 
      INTEGER NCLWENTR 
      INTEGER NCCENTR 
      INTEGER NPRESE 
      INTEGER NPSENTR 
      INTEGER NSPEHE 
      INTEGER NQENTR 
      INTEGER NDUM 
      INTEGER NNLONS 
      INTEGER NZA1 
      INTEGER NZA2 


!     ------------------------------------------------------------------

      END MODULE YOMEROB
