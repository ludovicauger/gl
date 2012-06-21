SUBROUTINE SUFGLIM

!**** SUBROUTINE SUFGLIM - SETUP THE FIRST GUESS ERRORS FLAG LIMITS

!          HEIKKI JARVINEN   ECMWF          15/MAR/1995

!*    METHOD
!     ------

!        FIRST GUESS ERRORS FLAG LIMITS ARE DEFINED

!*    INTERFACE
!     ---------

!     ***CALL*SUFGLIM

!*    EXTERNALS
!     ---------

!        SUFGLIM IS CALLED BY SUBROUTINE SCREEN

!**   MODIFICATIONS
!     -------------
!     98-05-15 Erik Andersson - Move BgQC limits in defrun + namelist.

!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT
USE YOMFGLIM , ONLY : RAVRWS   ,RDF060   ,RDF090   ,RDF120
USE YOMRPLIM , ONLY : RH300    ,RH800    ,RH1700   ,RH2300   ,&
           &RH3700   ,RP500    ,RP700    ,RP850    ,RP1000
USE YOMTHLIM , ONLY : RSCAWLI  ,RSCATLI  ,RREDTSL  ,RSHIDIS  ,&
           &RSCAFAC  ,NSCIND1  ,NSCIND2  ,NSCADIS  ,NSCAMIN  ,&
           &RSCADIS  ,NNSCMLE  ,RNSCMLE  ,NQSCMLE  ,RQSCMLE

IMPLICIT NONE

!     ------------------------------------------------------------------

!*       1.       FLAG LIMITS FOR FIRST GUESS CHECKS
!                 ----------------------------------

!*          1.1   WIND DIRECTION CHECK LIMITS

RAVRWS =  15._JPRB
RDF060 =  60._JPRB
RDF090 =  90._JPRB
RDF120 = 120._JPRB
!*
!     ------------------------------------------------------------------

!        2.       PRESSURE LIMITS FOR REPORTING PRACTICE CHECK
!                 --------------------------------------------
!*
!           2.1   PRESSURE LIMITS FOR SYNOP/TEMP/PILOT (IN PA)

RP500  =  50000._JPRB
RP700  =  70000._JPRB
RP850  =  85000._JPRB
RP1000 = 100000._JPRB
!*
!           2.2   HEIGHT LIMITS FOR SYNOP/TEMP/PILOT (IN M)

RH300  =    300._JPRB
RH800  =    800._JPRB
RH1700 =   1700._JPRB
RH2300 =   2300._JPRB
RH3700 =   3700._JPRB

!     ------------------------------------------------------------------

!*       3.       LIMITS FOR DATA THINNING
!                 ------------------------

!*          3.1   SPEED LIMIT FOR USE OF SCATT. WIND (IN M/S)

RSCAWLI = 25._JPRB

!*          3.2   SEA ICE CONCENTRATION LIMIT FOR USE OF SCATT. WIND (IN K)

RSCATLI = 0.01_JPRB

!*          3.3   LIMIT FOR SCATT AVERAGE DISTANCE TO THE CONE

NSCADIS     = 19

ALLOCATE(RSCADIS(NSCADIS))
WRITE(NULOUT,9990) 'RSCADIS  ',SIZE(RSCADIS  ),SHAPE(RSCADIS  )

NSCAMIN     = 100
RSCAFAC     = 1.5_JPRB
RSCADIS( 1) = 0.53_JPRB
RSCADIS( 2) = 0.55_JPRB
RSCADIS( 3) = 0.53_JPRB
RSCADIS( 4) = 0.54_JPRB
RSCADIS( 5) = 0.56_JPRB
RSCADIS( 6) = 0.59_JPRB
RSCADIS( 7) = 0.63_JPRB
RSCADIS( 8) = 0.68_JPRB
RSCADIS( 9) = 0.75_JPRB
RSCADIS(10) = 0.83_JPRB
RSCADIS(11) = 0.92_JPRB
RSCADIS(12) = 0.99_JPRB
RSCADIS(13) = 1.07_JPRB
RSCADIS(14) = 1.17_JPRB
RSCADIS(15) = 1.25_JPRB
RSCADIS(16) = 1.33_JPRB
RSCADIS(17) = 1.42_JPRB
RSCADIS(18) = 1.52_JPRB
RSCADIS(19) = 1.64_JPRB

!*          3.4   LIMIT FOR NSCAT AVERAGE MLE

NNSCMLE     = 24

ALLOCATE(RNSCMLE(NNSCMLE))
WRITE(NULOUT,9990) 'RNSCMLE  ',SIZE(RNSCMLE  ),SHAPE(RNSCMLE  )

RSCAFAC     = 1.5_JPRB
RNSCMLE(:)  = 50.0_JPRB

!*          3.5   LIMIT FOR QSCAT AVERAGE MLE

NQSCMLE     = 38

ALLOCATE(RQSCMLE(NQSCMLE))
WRITE(NULOUT,9990) 'RQSCMLE  ',SIZE(RQSCMLE  ),SHAPE(RQSCMLE  )

RSCAFAC     = 1.5_JPRB
RQSCMLE(:) = 50.0_JPRB

!*          3.5   TEMP/SYNOP MASS DATA REDUNDANCY REJ. LIMIT (IN PA)

RREDTSL = 5000._JPRB

!*          3.6   SHIP/DRIBU DISTANCE LIMIT (IN M) (= ONE DEGREE AT EQ.)

RSHIDIS = 111000._JPRB

!     ------------------------------------------------------------------

!*       4.       SETUP HELP ARRAYS TO DEDUCE TOVS SCANNING POSITION
!                 --------------------------------------------------

!*          4.1   FIRST ARRAY

NSCIND1( 1) = 1
NSCIND1( 2) = 2
NSCIND1( 3) = 3
NSCIND1( 4) = 4
NSCIND1( 5) = 5
NSCIND1( 6) = 6
NSCIND1( 7) = 1
NSCIND1( 8) = 2
NSCIND1( 9) = 3
NSCIND1(10) = 4
NSCIND1(11) = 5
NSCIND1(12) = 6
NSCIND1(13) = 1
NSCIND1(14) = 2
NSCIND1(15) = 3
NSCIND1(16) = 4
NSCIND1(17) = 5
NSCIND1(18) = 6
NSCIND1(19) = 1
NSCIND1(20) = 2
NSCIND1(21) = 3
NSCIND1(22) = 4
NSCIND1(23) = 5
NSCIND1(24) = 6
NSCIND1(25) = 1
NSCIND1(26) = 2
NSCIND1(27) = 3
NSCIND1(28) = 4
NSCIND1(29) = 5
NSCIND1(30) = 6

!*          4.2   SECOND ARRAY

NSCIND2( 1) = 1
NSCIND2( 2) = 2
NSCIND2( 3) = 3
NSCIND2( 4) = 1
NSCIND2( 5) = 2
NSCIND2( 6) = 3


!     ------------------------------------------------------------------

!        5.       RETURN
!                 ------
WRITE(NULOUT,'('' *** FIRST GUESS ERROR LIMITS ARE SET '')')
WRITE(NULOUT,'('' '')')

9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

RETURN
END SUBROUTINE SUFGLIM
