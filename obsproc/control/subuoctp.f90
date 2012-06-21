      SUBROUTINE SUBUOCTP(KOUT)

!**** SUBROUTINE SUBUOCTP - BUFR OBSERVATION TYPES AND SUB-TYPES

!        D. VASILJEVIC    ECMWF    01/09/1994

!     PURPOSE
!     -------

!        SET BUFR OBSERVATION TYPES AND SUB-TYPES

!**   INTERFACE
!     ---------

!        CALL SUBUOCTP(KOUT)
!     WHERE:
!           KOUT = OUTPUT UNIT

!        SUOBUCTP IS CALLED BY

!**   METHOD
!     ------

!        BUFR OBS. AND SUB-TYPES TYPES ARE DEFINED.

!**   EXTERNALS
!     ---------

!        NONE

!**   MODIFICATIONS
!     -------------

!-----------------------------------------------------------------------


      USE COMBUFR  , ONLY : NMXBOT   ,NMXBST
      USE YOMBOCTP , ONLY : NOBOBT   ,NOBOST   ,NBOTLSUR ,NBLSSTSY ,
     &            NBLSSTH1 ,NBLSSTSA ,NBLSSTH2 ,NBLSSTAS ,NBLSSTH3 ,
     &            NBOTLSSQ ,NBLSSYSQ ,NBLSH1SQ ,NBLSSASQ ,NBLSH2SQ ,
     &            NBLSASSQ ,NBLSH3SQ ,NBLSST   ,NBOTSSUR ,NBSSSTD1 ,
     &            NBSSSTAS ,NBSSSTRS ,NBSSSTS1 ,NBSSSTS2 ,NBSSSTD2 ,
     &            NBSSSTD3 ,NBOTSSSQ ,NBSSD1SQ ,NBSSASSQ ,NBSSRSSQ ,
     &            NBSSS1SQ ,NBSSS2SQ ,NBSSD2SQ ,NBSSD3SQ ,NBSSST   ,
     &            NBOTUPAS ,NBUSSTPI ,NBUSSTPS ,NBUSSTWP ,NBUSSTTS ,
     &            NBUSSTTD ,NBUSSTTM ,NBUSSTTE ,NBOTUPSQ ,NBUSPISQ ,
     &            NBUSPSSQ ,NBUSWPSQ ,NBUSTSSQ ,NBUSTDSQ ,NBUSTMSQ ,
     &            NBUSTESQ ,NBUAST   ,NBOTSATS ,NBSSTHT1 ,NBSSTHT2 ,
     &            NBSSTHT3 ,NBSSTHT4 ,NBSSTPAO ,NBSSTSLT ,NBSSTSPW ,
     &            NBSSTSHT ,NBSSTSME ,NBSSTTLT ,NBSSTTPW ,NBSSTTHT ,
     &            NBSSTTME ,NBOTSMSQ ,NBSHT1SQ ,NBSHT2SQ ,NBSHT3SQ ,
     &            NBSHT4SQ ,NBSPAOSQ ,NBSSLTSQ ,NBSSPWSQ ,NBSSHTSQ ,
     &            NBSSMESQ ,NBSTLTSQ ,NBSTPWSQ ,NBSTHTSQ ,NBSTMESQ ,
     &            NBSMST   ,NBOTAIRE ,NBAISTAI ,NBAISTCO ,NBAISTAM
      USE YOMBOCTP , ONLY :
     &            NBAISTAC ,NBOTAISQ ,NBAIAISQ ,NBAICOSQ ,NBAIAMSQ ,
     &            NBAIACSQ ,NBAIST   ,NBOTSATO ,NBSOSTTW ,NBSOSTWO ,
     &            NBSOSTT1 ,NBSOSTT2 ,NBOTSBSQ ,NBSOTWSQ ,NBSOWOSQ ,
     &            NBSOT1SQ ,NBSOT2SQ ,NBSOST86 ,NBSO86SQ ,NBSOST87 ,
     &            NBSO87SQ ,NBSAST   ,NBUSSTTR ,NBUSTRSQ ,NBUSSTRS ,
     &            NBOTERS1 ,NBERST01 ,NBERST02 ,NBERST03 ,NBOTERSQ ,
     &            NBER01SQ ,NBER02SQ ,NBER03SQ ,NBERST   ,NBOTPAOB ,
     &            NBPAST01 ,NBOTPASQ ,NBPA01SQ ,NBPAST   ,NBUSRSSQ ,
     &            NBSSTHT5 ,NBSHT5SQ ,NBSSSTTR ,NBSSTRSQ ,NBSSSTTI ,
     &            NBSSTISQ

#include "implic.h"
!*

!        1.       BUFR OBS. AND CODE TYPES (FROM SECTION 1)
!                 -----------------------------------------


!*          0.1    PRESET


!*          0.1.1  NO. OF BUFR OBS. TYPES

      NOBOBT   =   8
      IF(NOBOBT.GT.NMXBOT)           THEN
        WRITE(KOUT,'(''0ERROR IN SUBROUTINE SUBUOCTP'')')
        WRITE(KOUT,'('' NO. OF BUFR OBS. TYPES TOO LARGE'')')
        WRITE(KOUT,'('' NO. OF BUFR OBS. TYPES    :'',I10)') NOBOBT
        WRITE(KOUT,'('' MAX NO. OF BUFR OBS. TYPES:'',I10)') NMXBOT
        CALL ENDRUN
      ENDIF

!*          0.1.2  NO. OF BUFR OBS. CODE TYPES

      NOBOST   =  16
      IF(NOBOST.GT.NMXBST)           THEN
        WRITE(KOUT,'(''0ERROR IN SUBROUTINE SUBUOCTP'')')
        WRITE(KOUT,'('' NO. OF BUFR CODE TYPES TOO LARGE'')')
        WRITE(KOUT,'('' NO. OF BUFR CODE TYPES    :'',I10)') NOBOST
        WRITE(KOUT,'('' MAX NO. OF BUFR CODE TYPES:'',I10)') NMXBST
        CALL ENDRUN
      ENDIF

!*          1.1    LAND SURFACE

      NBOTLSUR   =   0
      NBOTLSSQ   =   1
      NBLSST     =   6

!*          1.1.1  SYNOP (NORMAL)

      NBLSSTSY   =   1
      NBLSSYSQ   =   1

!*          1.1.2  SYNOP (HIGH LEVEL) ; INVENTED

      NBLSSTH1   =   2
      NBLSH1SQ   =   2

!*          1.1.3  ABBREVIATED SYNOP (NORMAL)

      NBLSSTSA   =   9
      NBLSSASQ   =   3

!*          1.1.4  ABBREVIATED SYNOP (HIGH LEVEL) ; INVENTED

      NBLSSTH2   =  10
      NBLSH2SQ   =   4

!*          1.1.5  AUTOMATIC LAND SYNOP (NORMAL)

      NBLSSTAS   =   3
      NBLSASSQ   =   5

!*          1.1.6  AUTOMATIC LAND SYNOP (HIGH LEVEL) ; INVENTED

      NBLSSTH3   =   4
      NBLSH3SQ   =   6

!*          1.2    SEA SURFACE

      NBOTSSUR   =   1
      NBOTSSSQ   =   2
      NBSSST     =   7

!*          1.2.1  DRIBU 1

      NBSSSTD1   =  21
      NBSSD1SQ   =   1

!*          1.2.2  AUTOMATIC SHIP

      NBSSSTAS   =  13
      NBSSASSQ   =   2

!*          1.2.3  REDUCED SHIP

      NBSSSTRS   =  19
      NBSSRSSQ   =   3

!*          1.2.4  SHIP 1

      NBSSSTS1   =  11
      NBSSS1SQ   =   4

!*          1.2.5  SHIP 2

      NBSSSTS2   =   9
      NBSSS2SQ   =   5

!*          1.2.6  DRIBU 2 (BATHY)

      NBSSSTD2   =  22
      NBSSD2SQ   =   6

!*          1.2.7  DRIBU 3 (TESAC)

      NBSSSTD3   =  23
      NBSSD3SQ   =   7

!*          1.3    UPPER AIR SOUNDINGS

      NBOTUPAS   =   2
      NBOTUPSQ   =   3
      NBUAST     =   9

!*          1.3.1  PILOT

      NBUSSTPI   =  91
      NBUSPISQ   =   1

!*          1.3.2  PILOT SHIP

      NBUSSTPS   =  92
      NBUSPSSQ   =   2

!*          1.3.3  WIND PROFILERS

      NBUSSTWP   =  95
      NBUSWPSQ   =   3

!*          1.3.4  TEMP SHIP

      NBUSSTTS   = 102
      NBUSTSSQ   =   4

!*          1.3.5  TEMP DROP SONDE

      NBUSSTTD   = 103
      NBUSTDSQ   =   5

!*          1.3.6  MOBILE TEMP

      NBUSSTTM   = 106
      NBUSTMSQ   =   6

!*          1.3.7  TEMP

      NBUSSTTE   = 101
      NBUSTESQ   =   7

!*          1.3.8  ROCOB TEMP

      NBUSSTTR   = 104
      NBUSTRSQ   =   8

!*          1.3.9  SHIP ROCOB TEMP

      NBUSSTRS   = 105
      NBUSRSSQ   =   9

!*          1.4    SATELLITE SOUNDINGS

      NBOTSATS   =   3
      NBOTSMSQ   =   4
      NBSMST     =  16

!*          1.4.1  HIGH RESOLUTION TOVS


!*          1.4.1.1STANDARD TOVS

      NBSSTHT1   =   0
      NBSHT1SQ   =   1
      NBSSTHT2   =  51
      NBSHT2SQ   =   2

!*          1.4.1.2RTOVS

      NBSSTHT3   =  53
      NBSHT3SQ   =   3

!*          1.4.1.3ATOVS

      NBSSTHT4   =  54
      NBSHT4SQ   =   4
      NBSSTHT5   =  55
      NBSHT5SQ   =   5

!*          1.4.1.4TRMM

      NBSSSTTR   = 129
      NBSSTRSQ   =   6

!*          1.4.1.5TMI

      NBSSSTTI   = 130
      NBSSTISQ   =   7

!*          1.4.2  PAOB

      NBSSTPAO   = 161
      NBSPAOSQ   =   8

!*          1.4.3  SATEM, LOW LEVEL TEMPERATURES

      NBSSTSLT   =  61
      NBSSLTSQ   =   9

!*          1.4.4  SATEM, PWC

      NBSSTSPW   =  62
      NBSSPWSQ  =   10  

!*          1.4.5  SATEM, HIGH LEVEL TEMPERATURES

      NBSSTSHT   =  63
      NBSSHTSQ   =  11

!*          1.4.6  MERGED SATEM

      NBSSTSME   =  65
      NBSSMESQ   =  12

!*          1.4.7  250KM TOVS, LOW LEVEL TEMPERATURES

      NBSSTTLT   =  71
      NBSTLTSQ   =  13

!*          1.4.8  250KM TOVS, PWC

      NBSSTTPW   =  72
      NBSTPWSQ   =  14

!*          1.4.9  250KM TOVS, HIGH LEVEL TEMPERATURES

      NBSSTTHT   =  73
      NBSTHTSQ   =  15  

!*          1.4.10 MERGED 250KM TOVS

      NBSSTTME   =  75
      NBSTMESQ   =  16

!*          1.5    AIREPS

      NBOTAIRE   =   4
      NBOTAISQ   =   5
      NBAIST     =   4

!*          1.5.1  AIREP

      NBAISTAI   = 142
      NBAIAISQ   =   1

!*          1.5.2  COLBA

      NBAISTCO   = 143
      NBAICOSQ   =   2

!*          1.5.3  AMDAR

      NBAISTAM   = 144
      NBAIAMSQ   =   3  

!*          1.5.4  ACARS

      NBAISTAC   = 145
      NBAIACSQ   =   4

!*          1.6    SATOBS

      NBOTSATO   =   5
      NBOTSBSQ   =   6
      NBSAST     =   6

!*          1.6.1  TEMPERATURE+WIND SATOBS

      NBSOSTTW   =  82
      NBSOTWSQ   =   1

!*          1.6.2  WIND ONLY SATOBS

      NBSOSTWO   =  83
      NBSOWOSQ   =   2

!*          1.6.3  TEMPERATURE ONLY SATOB 1

      NBSOSTT1   =  84
      NBSOT1SQ   =   3

!*          1.6.4  TEMPERATURE ONLY SATOB 2

      NBSOSTT2   =  85
      NBSOT2SQ   =   4

!*          1.6.5  HIGH RESOLUTION VIS WIND SATOB

      NBSOST86   =  86
      NBSO86SQ   =   5

!*          1.6.6  AMV SATOB

      NBSOST87   =  87
      NBSO87SQ   =   6

!*          1.7    ERS-1/SSMI

      NBOTERS1   =  12
      NBOTERSQ   =   7
      NBERST     =   3

!*          1.7.1  ERS-1

      NBERST01   =   8
      NBER01SQ   =   1

!*          1.7.2  ERS-1

      NBERST02   = 122
      NBER02SQ   =   2

!*          1.7.3  SSMI

      NBERST03   = 127
      NBER03SQ   =   3

!*          1.8    PAOB

      NBOTPAOB   =  253
      NBOTPASQ   =    8
      NBPAST     =    1

!*          1.8.1  PAOB

      NBPAST01   = 164
      NBPA01SQ   =   1
!*
!-----------------------------------------------------------------------

!        2.       SETUP DONE
!                 ----------

      WRITE(KOUT,'(''0BUFR OBS./CODE TYPES SETUP'')')
!*
!-----------------------------------------------------------------------

!        3.       RETURN
!                 ------

      RETURN
      END SUBROUTINE SUBUOCTP
