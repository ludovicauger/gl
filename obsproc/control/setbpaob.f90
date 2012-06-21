      SUBROUTINE SETBPAOB(KOUT)

!**** SUBROUTINE SETBPAOB - DEFINE EXPECTED EXPANDED BUFR FORMAT FOR
!                           PAOB OBSERVATION TYPE AS WELL AS A
!                           NUMBER OF LOOKUP TABLES

!        D. VASILJEVIC     ECMWF     01/07/94

!     PURPOSE
!     -------

!        DEFINE THE EXPECTED EXPANDED BUFR FORMAT FOR PAOB
!     OBSERVATION TYPE AS WELL AS A NUMBER OF LOOKUP TABLES

!**   INTERFACE
!     ---------


!        CALL SETBPAOB(KOUT)
!     WHERE:
!           KOUT = OUTPUT UNIT

!        SETBPAOB IS CALLED BY

!     METHOD
!     ------

!        EXPECTED EXPANDED BUFR FORMAT IS STORE IN ARRAYS CBNAMES,
!     CBUNITS AND NBDESCR.

!     EXTERNALS
!     ---------

!        BUOCTMAP - MAP OBS./CODE TYPE
!        ENDRUN   - ABORT

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


      USE COMBUFR  , ONLY : NBUFRLN  ,NBUFRQC  ,NBYEAPOS ,NBMONPOS ,
     &            NBDAYPOS ,NBHOUPOS ,NBMINPOS ,NBSECPOS ,NBLATPOS ,
     &            NBLONPOS ,NBALTPOS ,NBPREPOS ,NBHAIPOS ,NBWDIPOS ,
     &            NBWSPPOS ,NBTEMPOS ,NBDEWPOS
      USE COMBUFRN , ONLY : NBDESCR
      USE COMBUFRC , ONLY : CBNAMES  ,CBUNITS
      USE YOMNUMC  , ONLY : NMDI
      USE YOMBOCTP , ONLY : NBOTPAOB ,NBPAST01

#include "implic.h"
!*

!        9.             DEFINE EXPANDED BUFR FORMAT FOR NEW PAOBS
!                       -----------------------------------------


!*          9.1         PAOBS

      CALL BUOCTMAP(KOUT,
     &              'CODETOSQ',NBOTPAOB,NBPAST01,IBOTSQN,IBSTSQN)
      I3 = IBOTSQN
      I2 = IBSTSQN
      NBUFRLN (I2,I3) =  11
      NBUFRQC (I2,I3) = NBUFRLN (I2,I3) + 1
      NBYEAPOS(I2,I3) =  1
      NBMONPOS(I2,I3) =  2
      NBDAYPOS(I2,I3) =  3
      NBHOUPOS(I2,I3) =  4
      NBMINPOS(I2,I3) =  5
      NBSECPOS(I2,I3) = NMDI
      NBLATPOS(I2,I3) =  6
      NBLONPOS(I2,I3) =  7
      NBALTPOS(I2,I3) = NMDI

      NBPREPOS(I2,I3) =  8
      NBHAIPOS(I2,I3) = NMDI
      NBWDIPOS(I2,I3) = NMDI
      NBWSPPOS(I2,I3) = NMDI
      NBTEMPOS(I2,I3) = 11
      NBDEWPOS(I2,I3) = NMDI

!*          9.1.1       EXPECTED VALUES FOR CBNAME SARRAY

      CBNAMES(  1,I2,I3)='YEAR'
      CBNAMES(  2,I2,I3)='MONTH'
      CBNAMES(  3,I2,I3)='DAY'
      CBNAMES(  4,I2,I3)='HOUR'
      CBNAMES(  5,I2,I3)='MINUTE'
      CBNAMES(  6,I2,I3)='LATITUDE (HIGH ACCURACY)'
      CBNAMES(  7,I2,I3)='LONGITUDE (HIGH ACCURACY)'
      CBNAMES(  8,I2,I3)='PRESSURE REDUCED TO MEAN SEA LEVEL'
      CBNAMES(  9,I2,I3)='PRESSURE'
      CBNAMES( 10,I2,I3)='PRESSURE'
      CBNAMES( 11,I2,I3)='VIRTUAL TEMPERATURE'

!*          9.1.2       EXPECTED VALUES FOR CBUNITS ARRAY

      CBUNITS(  1,I2,I3)='YEAR'
      CBUNITS(  2,I2,I3)='MONTH'
      CBUNITS(  3,I2,I3)='DAY'
      CBUNITS(  4,I2,I3)='HOUR'
      CBUNITS(  5,I2,I3)='MINUTE'
      CBUNITS(  6,I2,I3)='DEGREE'
      CBUNITS(  7,I2,I3)='DEGREE'
      CBUNITS(  8,I2,I3)='PA'
      CBUNITS(  9,I2,I3)='PA'
      CBUNITS( 10,I2,I3)='PA'
      CBUNITS( 11,I2,I3)='K'

!*          9.1.3       EXPECTED VALUES FOR NBDESCR ARRAY

      NBDESCR(  1,I2,I3)= 004001
      NBDESCR(  2,I2,I3)= 004002
      NBDESCR(  3,I2,I3)= 004003
      NBDESCR(  4,I2,I3)= 004004
      NBDESCR(  5,I2,I3)= 004005
      NBDESCR(  6,I2,I3)= 005001
      NBDESCR(  7,I2,I3)= 006001
      NBDESCR(  8,I2,I3)= 010051
      NBDESCR(  9,I2,I3)= 007004
      NBDESCR( 10,I2,I3)= 007004
      NBDESCR( 11,I2,I3)= 012007
!*
!-----------------------------------------------------------------------

!        11.            RETURN
!                       ------

      RETURN
      END SUBROUTINE SETBPAOB
