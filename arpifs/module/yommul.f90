      MODULE YOMMUL

      IMPLICIT NONE
      SAVE

!     ------------------------------------------------------------------

!*    Multi-tasking control

!     M      : ZONAL WAVE NUMBER
!     MLAT   : LATITUDE
!     N      : TOTAL WAVE NUMBER
!     NVEROU : MULTI-TASKING LOCK
!     MCSET  : OBSERVATION SET NUMBER


      INTEGER, PARAMETER :: JPTASKS=16 
      INTEGER NTSKCA(9,JPTASKS) 
      INTEGER M 
      INTEGER MLAT 
      INTEGER N 
      INTEGER NVEROU 
      INTEGER MCSET 
      INTEGER NCGPC 
      INTEGER NTSKCAP 
      INTEGER NSTKSZ 
      INTEGER NSTKINC 


!     ------------------------------------------------------------------
      END MODULE YOMMUL
