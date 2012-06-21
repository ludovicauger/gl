      SUBROUTINE SUCMABDF

!**** SUBROUTINE SUCMABDF - CMA BODY ENTRY (FIXED PART) FORMAT

!        D. VASILJEVIC     ECMWF    30/08/1994

!     PURPOSE
!     -------

!        SET CMA BODY ENTRY (FIXED PART) FORMAT

!**   INTERFACE
!     ---------

!        SUCMABDF IS CALLED BY SUCMAF

!     METHOD
!     ------

!        CMA BODY ENTRY (FIXED PART) FORMAT IS SET.

!     EXTERNALS
!     ---------

!        SUCMBDFP - FIXED PART BODY PACKED INFO. FORMAT

!     MODIFICATIONS
!     -------------

!-----------------------------------------------------------------------


      USE YOMCMBDY , ONLY : NCMFBL   ,NCMFIBL  ,NCMFRBL  ,NCMVNM   ,
     &            NCMVCO   ,NCMRDFL  ,NCMFLG   ,NCMDSTA  ,NCMDEV1  ,
     &            NCMDBLE  ,NCMESQN  ,NCMPPP   ,NCMPRL   ,NCMVAR   ,
     &            NCMOMN   ,NCMOMF   ,NCMFOE   ,NCMOER   ,NCMRER   ,
     &            NCMPER   ,NCMFGE   ,NCMFGC1  ,NCMFGC2

#include "implic.h"
!*

!        1.       BODY ENTRY, FIXED (INTEGER) PART FORMAT
!                 ---------------------------------------


!*          1.1    VARIABLE NUMBER

      NCMVNM   =   1

!*          1.2    VERTICAL COORDINATE TYPE

      NCMVCO   =   2

!*          1.3    OBSERVATION FLAGS (RDB)

      NCMRDFL  =   3

!*          1.4    OBSERVATION FLAGS (ANALYSIS)

      NCMFLG   =   4

!*          1.5    OBSERVATION STATUS

      NCMDSTA  =   5

!*          1.6   OBSERVATION EVENTS (PART 1)

      NCMDEV1  =   6

!*          1.7   OBSERVATION BLACKLIST EVENTS

      NCMDBLE  =   7

!*          1.8   BODY ENTRY SEQUENCE NO.

      NCMESQN  =   8
!*
!-----------------------------------------------------------------------

!        2.       BODY ENTRY, FIXED (REAL) PART FORMAT
!                 ------------------------------------


!*          2.1    VERTICAL COORDINATE REFERENCE 1

      NCMPPP   =   9

!*          2.2    VERTICAL COORDINATE REFERENCE 2

      NCMPRL   =  10

!*          2.3    OBSERVED VARIABLE

      NCMVAR   =  11

!*          2.4    OBSERVED MINUS ANALYSED VALUE

      NCMOMN   =  12

!*          2.5    OBSERVED MINUS FIRST GUESS VALUE

      NCMOMF   =  13

!*          2.7    FINAL OBSERVATION ERROR

      NCMFOE   =  14

!*          2.8    OBSERVATION ERROR

      NCMOER   =  15

!*          2.9    REPRESENTATIVENESS ERROR

      NCMRER   =  16

!*          2.10   PERSISTENCE ERROR

      NCMPER   =  17

!*          2.11   FIRST GUESS ERROR

      NCMFGE   =  18

!*          2.12  FIRST GUESS CHECK CONSTANT 1

      NCMFGC1  =  19

!*          2.13  FIRST GUESS CHECK CONSTANT 2

      NCMFGC2  =  20
!*
!-----------------------------------------------------------------------

!        3.       BODY ENTRY TOTALS
!                 -----------------


!*          3.1    FIXED PART BODY ENTRY TOTAL LENGTH

      NCMFBL   =  20

!*          3.2    FIXED PART BODY ENTRY TOTAL LENGTH OF INTEGER SECTION

      NCMFIBL  =   8

!*          3.3    FIXED PART BODY ENTRY TOTAL LENGTH OF REAL SECTION

      NCMFRBL  =   NCMFBL - NCMFIBL
!*
!-----------------------------------------------------------------------

!        4.       PACKED INFO FORMAT
!                 ------------------

      CALL SUCMBDFP
!*
!-----------------------------------------------------------------------

!        5.       RETURN
!                 ------

      RETURN
      END SUBROUTINE SUCMABDF
