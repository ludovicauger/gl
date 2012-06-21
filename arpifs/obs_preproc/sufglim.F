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

!     ------------------------------------------------------------------


      USE YOMLUN   , ONLY : NULOUT
      USE YOMFGLIM , ONLY : RMULWF   ,RMULZF   ,RMULPS   ,RMULDZ   ,
     &            RMULTF   ,RMULRH   ,RMULQF   ,RAVRWS   ,RDF060   ,
     &            RDF090   ,RDF120
      USE YOMRPLIM , ONLY : RH300    ,RH800    ,RH1700   ,RH2300   ,
     &            RH3700   ,RP500    ,RP700    ,RP850    ,RP1000
      USE YOMTHLIM , ONLY : RSCAWLI  ,RSCATLI  ,RREDTSL  ,RSHIDIS  ,
     &            RSCAFAC  ,NSCIND1  ,NSCIND2  ,NSCADIS  ,NSCAMIN  ,
     &            RSCADIS

      IMPLICIT LOGICAL(L)


!     ------------------------------------------------------------------

!*       1.       FLAG LIMITS FOR FIRST GUESS CHECKS
!                 ----------------------------------

!*          1.1   WIND

      RMULWF( 1) =  8.00
      RMULWF( 2) = 18.00
      RMULWF( 3) = 20.00

!*          1.2   GEOPOTENTIAL

      RMULZF( 1) = 12.25
      RMULZF( 2) = 25.00
      RMULZF( 3) = 36.00

!*          1.3   SURFACE PRESSURE

      RMULPS( 1) = 12.25
      RMULPS( 2) = 25.00
      RMULPS( 3) = 36.00

!*          1.4   THICKNESS

      RMULDZ( 1) =  2.25
      RMULDZ( 2) =  5.06
      RMULDZ( 3) =  7.56

!*          1.5   TEMPERATURE

      RMULTF( 1) =  6.50
      RMULTF( 2) = 13.00
      RMULTF( 3) = 15.60

!*          1.6   RELATIVE HUMIDITY

      RMULRH( 1) =  9.00
      RMULRH( 2) = 16.00
      RMULRH( 3) = 25.00

!*          1.7   SPECIFIC HUMIDITY

      RMULQF( 1) =  9.00
      RMULQF( 2) = 16.00
      RMULQF( 3) = 25.00

!*          1.8   WIND DIRECTION CHECK LIMITS

      RAVRWS =  15.
      RDF060 =  60.
      RDF090 =  90.
      RDF120 = 120.
!*
!     ------------------------------------------------------------------

!        2.       PRESSURE LIMITS FOR REPORTING PRACTICE CHECK
!                 --------------------------------------------
!*
!           2.1   PRESSURE LIMITS FOR SYNOP/TEMP/PILOT (IN PA)

      RP500  =  50000.
      RP700  =  70000.
      RP850  =  85000.
      RP1000 = 100000.
!*
!           2.2   HEIGHT LIMITS FOR SYNOP/TEMP/PILOT (IN M)

      RH300  =    300.
      RH800  =    800.
      RH1700 =   1700.
      RH2300 =   2300.
      RH3700 =   3700.

!     ------------------------------------------------------------------

!*       3.       LIMITS FOR DATA THINNING
!                 ------------------------

!*          3.1   SPEED LIMIT FOR USE OF SCATT. WIND (IN M/S)

      RSCAWLI = 25.

!*          3.2   SST LIMIT FOR USE OF SCATT. WIND (IN K)

      RSCATLI = 273.

!*          3.3   LIMIT FOR SCATT AVERAGE DISTANCE TO THE CONE

      NSCADIS     = 19

      ALLOCATE(RSCADIS(NSCADIS))
      WRITE(NULOUT,9990) 'RSCADIS  ',SIZE(RSCADIS  ),SHAPE(RSCADIS  )

      NSCAMIN     = 500
      RSCAFAC     = 1.5
      RSCADIS( 1) = 0.53
      RSCADIS( 2) = 0.55
      RSCADIS( 3) = 0.53
      RSCADIS( 4) = 0.54
      RSCADIS( 5) = 0.56
      RSCADIS( 6) = 0.59
      RSCADIS( 7) = 0.63
      RSCADIS( 8) = 0.68
      RSCADIS( 9) = 0.75
      RSCADIS(10) = 0.83
      RSCADIS(11) = 0.92
      RSCADIS(12) = 0.99
      RSCADIS(13) = 1.07
      RSCADIS(14) = 1.17
      RSCADIS(15) = 1.25
      RSCADIS(16) = 1.33
      RSCADIS(17) = 1.42
      RSCADIS(18) = 1.52
      RSCADIS(19) = 1.64

!*          3.4   TEMP/SYNOP MASS DATA REDUNDANCY REJ. LIMIT (IN PA)

      RREDTSL = 5000.

!*          3.4   SHIP/DRIBU DISTANCE LIMIT (IN M) (= ONE DEGREE AT EQ.)

      RSHIDIS = 111000.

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
