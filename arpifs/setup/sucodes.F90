SUBROUTINE SUCODES

!**** SUBROUTINE SUCODES -  VARIOUS CODES

!        D. VASILJEVIC    ECMWF    07/09/1994

!**   PURPOSE
!     -------

!        VARIOUS CODES ARE DEFINED.

!**   INTERFACE
!     ---------

!        SUCODES IS CALLED BY

!**   METHOD
!     ------

!        FOR VARIOUS CODES VALUES OR/AND EXPLANATIONS GIVEN.

!**   EXTERNALS
!     ---------

!**   MODIFICATIONS
!     -------------
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Hamrud      01-Dec-2003 CY28R1 Cleaning
!        K. Yessad (Jan 2010): remove useless variables.
!        A. Geer       28-Dec-2016 Remove useless TOVS variables
!-----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMNMCOD , ONLY : NPRESCD  ,NPRESVC  ,NTOVCVC  ,&
 & NSCACVC  ,NMXSBI1  ,NSBI1    ,NMXSBI2  ,NSBI2I2  

!-----------------------------------------------------------------------

IMPLICIT NONE
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUCODES',0,ZHOOK_HANDLE)
!-----------------------------------------------------------------------

!*
!-----------------------------------------------------------------------

!        2.         SYNOP PRESSURE CODES
!                   --------------------

!*          2.1     CODES

NPRESCD ( 1) =   0
NPRESCD ( 2) =   1
NPRESCD ( 3) =   2
NPRESCD ( 4) =   3
NPRESCD ( 5) =   4
NPRESCD ( 6) =   5
NPRESCD ( 7) =   6
NPRESCD ( 8) =   7
NPRESCD ( 9) =   8
NPRESCD (10) =   9
NPRESCD (11) =  10
NPRESCD (12) =  11
NPRESCD (13) =  12

!*
!-----------------------------------------------------------------------

!        3.         VERTICAL COORDINATE CODES
!                   -------------------------

!*          3.1     PRESSURE VERTICAL COORDINATE

NPRESVC = 1


!*          3.3     TOVS CHANNEL

NTOVCVC = 3

!*          3.4     SCATT. CHANNEL

NSCACVC = 4
!*
!-----------------------------------------------------------------------

!        4.         SATOB I1 AND I2I2 CODES
!                   -----------------------
!                   SATOB I1, WMO CODE 1761, NAME OF COUNTRY:
!                   - I1 =   0 ; EUROPE
!                   - I1 =   1 ; JAPAN
!                   - I1 =   2 ; USA 
!                   - I1 =   3 ; USSR
!                   - I1 =   4 ; INDIA
!                   SATOB I2I2, SATELLITE INDICATOR FIGURE
!                   - I2I2 =   4 ; METEOSAT
!                   - I2I2 = 177 ; PRETORIA
!                   - I2I2 =   0 ; GOES
!                   - I2I2 =   3 ; JAPAN
!                   - I2I2 =  20 ; INDIA
!                   THEY ARE WORKED OUT FROM SATOB STATION ID.:
!                   - STID<100 --> GOES
!                   - STID<200 --> METEOSAT
!                   - STID<300 --> INDIAN SATOB
!                   - STID<500 --> JAPAN

!*          4.1     I1

NMXSBI1 = 5

!*          4.1.1   EUROPE

NSBI1  ( 1) =   0

!*          4.1.2   JAPAN

NSBI1  ( 2) = 1

!*          4.1.3   USA

NSBI1  ( 3) =   2

!*          4.1.4   USSR

NSBI1  ( 4) =   3

!*          4.1.5   INDIA

NSBI1  ( 5) =   4

!*          4.2     I2I2

NMXSBI2 = 5

!*          4.2.1   METEOSAT

NSBI2I2( 1) =   4

!*          4.2.2   PRETORIA

NSBI2I2( 2) = 177

!*          4.2.3   GOES

NSBI2I2( 3) =   0

!*          4.2.4   JAPAN

NSBI2I2( 4) =   3

!*          4.2.5   INDIA

NSBI2I2( 5) =  20

!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUCODES',1,ZHOOK_HANDLE)
END SUBROUTINE SUCODES
