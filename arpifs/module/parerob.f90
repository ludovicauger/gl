      MODULE PAREROB

      IMPLICIT NONE
      SAVE

!*
!     PAREROB   D. VASILJEVIC  91/03/05

!     DIMENSIONS FOR ARRAYS FOR OBS. ERROR CORRELATION


!     VARIABLE     / TYPE /               MEANING
!     --------       ----                 ------
!     JPMXXENT        I     MAX. NO. OF X ENTRIES IN THE CORREL. TABLE
!     JPMXYENT        I     MAX. NO. OF Y ENTRIES IN THE CORREL. TABLE
!     JPRZPAR         I
!     JPCZR           I
!     JPCXR           I
!     JPCZRCOR        I
!*

      INTEGER, PARAMETER :: JPMXXENT=9 
      INTEGER, PARAMETER :: JPMXYENT=9 
      INTEGER, PARAMETER :: JPRZPAR=10 
      INTEGER, PARAMETER :: JPCZR=8 
      INTEGER, PARAMETER :: JPCXR=8 
      INTEGER, PARAMETER :: JPCZRCOR=2 

!     ------------------------------------------------------------------

      END MODULE PAREROB
