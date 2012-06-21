      SUBROUTINE SUSIMF

!**** SUBROUTINE SUSIMF - SIMULATED DATA FORMAT

!        D. VASILJEVIC     ECMWF    30/08/1994

!**   PURPOSE
!     -------

!        SET SIMULATED DATA FORMAT

!**   INTERFACE
!     ---------

!        SUSIMF IS CALLED BY

!**   METHOD
!     ------

!        SIMULATED DATA FORMAT IS SET.

!**   EXTERNALS
!     ---------

!        NONE

!-----------------------------------------------------------------------


      USE YOMSIMF  , ONLY : NSIDDRL  ,NSIDATE  ,NSITIME  ,NSIMHEL  ,
     &            NSIRLN   ,NSIOTP   ,NSICTP   ,NSILAT   ,NSILON   ,
     &            NSIALT   ,NSIDAT   ,NSITIM   ,NSILEV   ,NSITIQ   ,
     &            NSIMBEL  ,NSIPPP   ,NSIPRL   ,NSIUVL   ,NSIUER   ,
     &            NSIVVL   ,NSIVER   ,NSIHVL   ,NSIHER   ,NSITVL   ,
     &            NSITER   ,NSITDVL  ,NSITDER  ,NSIRHVL  ,NSIRHER  ,
     &            NSIQVL   ,NSIQER   ,NSITHVL  ,NSITHER  ,NSIPWVL  ,
     &            NSIPWER  ,NSIDUVL  ,NSIDUER  ,NSIDVVL  ,NSIDVER  ,
     &            NSIRAVL  ,NSIRAER  ,NSIMBELB ,NSIPPPB  ,NSIPRLB  ,
     &            NSIDDUB  ,NSIFFVB  ,NSIHHB   ,NSITTB   ,NSITDB   ,
     &            NSIPWCB  ,NSIRADB  ,NSIS0B

#include "implic.h"
!*

!        1.       SIMULATED DATA DDR FORMAT
!                 -------------------------


!*          1.1    DDR LEN.

      NSIDDRL =  2

!*          1.2    DDR POINTERS

      NSIDATE =  1
      NSITIME =  2
!*
!-----------------------------------------------------------------------

!        2.        SIMULATED DATA HEADER FORMAT
!                  ----------------------------


!*          2.1    HEADER LEN.

      NSIMHEL = 10

!*          2.2    HEADER POINTERS

      NSIRLN  =  1
      NSIOTP  =  2
      NSICTP  =  3
      NSILAT  =  4
      NSILON  =  5
      NSIALT  =  6
      NSIDAT  =  7
      NSITIM  =  8
      NSILEV  =  9
      NSITIQ  = 10
!*
!-----------------------------------------------------------------------

!        3.        SIMULATED DATA BODY ENTRY FORMAT
!                  --------------------------------


!*          3.1    NON-BUFR VERSION


!*          3.1.1  BODY ENTRY LEN.

      NSIMBEL = 27

!*          3.1.2  BODY ENTRY POINTERS

      NSIPPP  =  1
      NSIPRL  =  2
      NSIUVL  =  3
      NSIUER  =  4
      NSIVVL  =  5
      NSIVER  =  6
      NSIHVL  =  7
      NSIHER  =  8
      NSITVL  =  9
      NSITER  = 10
      NSITDVL = 11
      NSITDER = 12
      NSIRHVL = 13
      NSIRHER = 14
      NSIQVL  = 15
      NSIQER  = 16
      NSITHVL = 17
      NSITHER = 18
      NSIPWVL = 19
      NSIPWER = 20
      NSIDUVL = 21
      NSIDUER = 22
      NSIDVVL = 23
      NSIDVER = 24
      NSIRAVL = 25
      NSIRAER = 26

!*          3.2    BUFR VERSION


!*          3.2.1  BODY ENTRY LEN.

      NSIMBELB= 10

!*          3.2.2  BODY ENTRY POINTERS

      NSIPPPB =  1
      NSIPRLB =  2
      NSIDDUB =  3
      NSIFFVB =  4
      NSIHHB  =  5
      NSITTB  =  6
      NSITDB  =  7
      NSIPWCB =  8
      NSIRADB =  9
      NSIS0B  = 10
!*
!-----------------------------------------------------------------------

!        4.       RETURN
!                 ------

      RETURN
      END SUBROUTINE SUSIMF
