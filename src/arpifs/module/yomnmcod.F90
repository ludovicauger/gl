MODULE YOMNMCOD

USE PARKIND1  ,ONLY : JPIM

USE PARCMA, ONLY : JPMXPCD, JPMXSBI1, JPMXSBI2

IMPLICIT NONE

SAVE

!*     YOMNMCOD - VARIOUS CMA CODES (NUMERICAL VERSION)

!        D. VASILJEVIC   ECMWF     15/09/94

!     SYNOP PRESSURE CODES:

!     NAME        TYPE                   MEANING
!     ----        ----                   -------
!     NPRESCD( 1)   I     SEA LEVEL PRESSURE
!     NPRESCD( 2)   I     STATION LEVEL PRESSURE
!     NPRESCD( 3)   I     850MB GEOPOTENTIAL
!     NPRESCD( 4)   I     700MB GEOPOTENTIAL
!     NPRESCD( 5)   I     500GPM PRESSURE
!     NPRESCD( 6)   I     1000GPM PRESSURE
!     NPRESCD( 7)   I     2000GPM PRESSURE
!     NPRESCD( 8)   I     3000GPM PRESSURE
!     NPRESCD( 9)   I     4000GPM PRESSURE
!     NPRESCD(10)   I     900MB GEOPOTENTIAL
!     NPRESCD(11)   I     1000MB GEOPOTENTIAL
!     NPRESCD(12)   I     500MB GEOPOTENTIAL
!     NPRESCD(13)   I     925MB GEOPOTENTIAL

!     TEMP/PILOT LEVEL ID.:

!     NAME        TYPE                   MEANING
!     ----        ----                   -------
!     VERTICAL COORDINATE CODES

!     NAME        TYPE                   MEANING
!     ----        ----                   -------
!     NPRESVC       I     PRESSURE VERTICAL COORDINATE
!     NHEIGVC       I     HEIGHT VERTICAL COORDINATE
!     NTOVCVC       I     TOVS CHANNEL
!     NSCACVC       I     SCATT. CHANNEL

!     SATOB I1 AND I2I2 CODES:

!     NAME        TYPE                   MEANING
!     ----        ----                   -------
!     NMXSBI1       I     MAX. NO. OF I1 CODES
!     NSBI1  ( 1)   I     EUROPE
!     NSBI1  ( 2)   I     JAPAN
!     NSBI1  ( 3)   I     USA
!     NSBI1  ( 4)   I     USSR
!     NSBI1  ( 5)   I     INDIA
!     NMXSBI2       I     MAX. NO. OF I2I2 CODES
!     NSBI2I2( 1)   I     METEOSAT
!     NSBI2I2( 2)   I     PRETORIA
!     NSBI2I2( 3)   I     GOES
!     NSBI2I2( 4)   I     JAPAN
!     NSBI2I2( 5)   I     INDIA


INTEGER(KIND=JPIM) :: NPRESCD(JPMXPCD)
INTEGER(KIND=JPIM) :: NPRESVC
INTEGER(KIND=JPIM) :: NTOVCVC
INTEGER(KIND=JPIM) :: NSCACVC
INTEGER(KIND=JPIM) :: NMXSBI1
INTEGER(KIND=JPIM) :: NSBI1(JPMXSBI1)
INTEGER(KIND=JPIM) :: NMXSBI2
INTEGER(KIND=JPIM) :: NSBI2I2(JPMXSBI2)

!-----------------------------------------------------------------------

END MODULE YOMNMCOD
