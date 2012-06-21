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


      USE PARBUFR  , ONLY : JPMXGIBL ,JPMXGRBL ,JPMXBR   ,JPBUFRE  ,
     &            JPMXBSTN
      USE COMBUFR  , ONLY : NMXBOT   ,NMXBST   ,NMXBUEL  ,NMXGIBUL ,
     &            NMXGRBUL ,NMXBR    ,NPBFLI   ,NPSUP    ,NPSEC0   ,
     &            NPSEC1   ,NPSEC2   ,NPSEC3   ,NPSEC4   ,NPKEY    ,
     &            NPELEM   ,NPVALS   ,NPDREP   ,NPCVALS  ,
     &            NBUFRED  ,NPBUFRE  ,
     &            NBUFCELM ,NBUFCPKT ,NBUFCPFM ,NMXBSTN

#include "implic.h"
!*
!-----------------------------------------------------------------------

!        2.       SHARED BUFR GENERAL COMMON VARIABLES
!                 ------------------------------------


!*          2.1   MAX. NO. OF BUFR OBS. TYPES

      NMXBOT  =         8

!*          2.2   MAX. NO. OF BUFR SUBTYPES

!*          2.2.1 AS DEFINED IN THE SYSTEM

      NMXBST  =        16

!*          2.2.2 TOTAL (FROM 0)

      NMXBSTN =       255

!*          2.3   MAX. NO. OF BUFR ELEMENTS IN EXPECTED ARRAYS

      NMXBUEL =       156

!*          2.4   LENGTH OF VARIOUS BUFR RELATED ARRAYS

!     NMXGIBUL=     8193
      NMXGIBUL=     JPMXGIBL
!     NMXGRBUL=     8193
      NMXGRBUL=     JPMXGRBL
!     NMXBR   =   200000
      NMXBR   =   JPMXBR
      NPBFLI  =    65537
      NPSUP   =        9
      NPSEC0  =        3
      NPSEC1  =       40
      NPSEC2  =       64
      NPSEC3  =        4
      NPSEC4  =        2
      NPKEY   =       46
      NPELEM  =    40000
      NPVALS  =   350000
      NPCVALS =   NPVALS
      NPDREP  =      100


!*          2.5   BUFR COMPRESSION RELATED PARAMETERS/ARRAYS

      DO JSET = 0,JPMXBSTN
      NBUFCELM(JSET) = 0
      NBUFCPKT(JSET) = 1
      NBUFCPFM(JSET) = 0
      ENDDO


!*          2.5.1 TOVS/RTOVS

      NBUFCELM(  0) =    0
      NBUFCPKT(  0) =    1
      NBUFCPFM(  0) =    0
      NBUFCELM( 51) =17500
      NBUFCPKT( 51) =   20
      NBUFCPFM( 51) =    2
      NBUFCELM( 53) =17500
      NBUFCPKT( 53) =   20
      NBUFCPFM( 53) =    4

!*          2.5.2 ATOVS

      NBUFCELM( 54) = 8750
      NBUFCPKT( 54) =   40
      NBUFCPFM( 54) =    2
      NBUFCELM( 55) = 8750
      NBUFCPKT( 55) =   40
      NBUFCPFM( 55) =    2

!*          2.5.3 SSMI/TRMM

      NBUFCELM(127) = 8750
      NBUFCPKT(127) =   40
      NBUFCPFM(127) =    2
      NBUFCELM(129) = 8750
      NBUFCPKT(129) =   40
      NBUFCPFM(129) =    2

!*          2.5.4 SCAT

      NBUFCELM(  8) =    0
      NBUFCPKT(  8) =    1
      NBUFCPFM(  8) =    0
      NBUFCELM(122) = 2800
      NBUFCPKT(122) =  125
      NBUFCPFM(122) =    1

!*          2.5.5 SATOB

      NBUFCELM( 82) =    0
      NBUFCPKT( 82) =    1
      NBUFCPFM( 82) =    0
      NBUFCELM( 87) =    0
      NBUFCPKT( 87) =    1
      NBUFCPFM( 87) =    0

!*          2.6   BUFR EDITION LIST


!*          2.6.1 PRESET FULL LIST

      DO JBE = 1 , JPBUFRE
        NBUFRED(JBE)=-1
      ENDDO

!*          2.6.2 ACTUAL LEN. OF BUFR EDITION LIST

      NPBUFRE =        1

!*          2.6.3 ACCEPTABLE BUFR EDITIONS

      NBUFRED( 1)=     3
!*
!-----------------------------------------------------------------------

!        3.       RETURN
!                 ------

      RETURN
      END SUBROUTINE SETCOMBU
