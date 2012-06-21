      SUBROUTINE SETCOMBU(KOUT)

!**** SUBROUTINE SETCOMBU - DEFINE SOME BUFR GENERAL COMMON VARIABLES

!        D. VASILJEVIC   ECMWF     05/9/94

!     PURPOSE
!     -------

!        DEFINE SOME BUFR GENERAL COMMON VARIABLES

!**   INTERFACE
!     ---------

!        CALL SETCOMBU(KOUT)
!     WHERE:
!           KOUT  = OUTPUT UNIT

!        SETCOMBU IS CALLED FROM SUBROUTINES

!**   METHOD
!     ------


!-----------------------------------------------------------------------


      USE PARBUFR  , ONLY : JPMXGIBL ,JPMXGRBL ,JPMXBR
      USE COMBUFR  , ONLY : NMXBOT   ,NMXBST   ,NMXBUEL  ,NMXGIBUL ,
     &            NMXGRBUL ,NMXBR    ,NPBFLI   ,NPSUP    ,NPSEC0   ,
     &            NPSEC1   ,NPSEC2   ,NPSEC3   ,NPSEC4   ,NPKEY    ,
     &            NPELEM   ,NPVALS   ,NPDREP   ,NPCVALS  ,NPTSELM  ,
     &            NPTSPKT  ,NPTSPFM  ,NPSCELM  ,NPSCPKT  ,NPSCPFM

#include "implic.h"
!*
!-----------------------------------------------------------------------

!        2.       SHARED BUFR GENERAL COMMON VARIABLES
!                 ------------------------------------


!*          2.1   MAX. NO. OF BUFR OBS. TYPES

      NMXBOT  =         8

!*          2.2   MAX. NO. OF BUFR SUBTYPES

      NMXBST  =        12

!*          2.3   MAX. NO. OF BUFR ELEMENTS IN EXPECTED ARRAYS

      NMXBUEL =       110

!*          2.4   LENGTH OF VARIOUS BUFR RELATED ARRAYS

!     NMXGIBUL=     8193
      NMXGIBUL=     JPMXGIBL
!     NMXGRBUL=     8193
      NMXGRBUL=     JPMXGRBL
!     NMXBR   =   200000
      NMXBR   =   JPMXBR
      NPBFLI  =     8193
      NPSUP   =        9
      NPSEC0  =        3
      NPSEC1  =       40
      NPSEC2  =       64
      NPSEC3  =        4
      NPSEC4  =        2
      NPKEY   =       46
      NPELEM  =    20000
      NPVALS  =    80000
      NPCVALS =   NPVALS
      NPDREP  =      100

      NPTSELM =     2000
      NPTSPKT =       40
      NPTSPFM =        2

      NPSCELM =      320
      NPSCPKT =      250
      NPSCPFM =        1
!*
!-----------------------------------------------------------------------

!        3.       RETURN
!                 ------

      RETURN
      END SUBROUTINE SETCOMBU
