      MODULE YOMINSTP

      IMPLICIT NONE
      SAVE


!*     YOMINSTP - INSTRUMENT TYPES

!        D. VASILJEVIC   ECMWF     15/9/94


!     NAME      TYPE                  MEANING
!     ----      ----                  -------
!     NSHPINTP    I    SYNOP (LAND STATION) INSTRUMENT TYPE
!     NSHPINTP    I    SHIP INSTRUMENT TYPE

!     NACFINTP    I    AIREP INSTRUMENT TYPE

!     NSTBITGO    I    GOES
!     NSTBITME    I    METEOSAT
!     NSTBITIN    I    INDIAN
!     NSTBITJA    I    JAPAN

      INTEGER NSYNINTP 
      INTEGER NSHPINTP 
      INTEGER NACFINTP 
      INTEGER NSTBITGO 
      INTEGER NSTBITME 
      INTEGER NSTBITIN 
      INTEGER NSTBITJA 



!-----------------------------------------------------------------------

      END MODULE YOMINSTP
