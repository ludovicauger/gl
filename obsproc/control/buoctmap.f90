      SUBROUTINE BUOCTMAP(KOUT ,
     &                    CDMAP,KOBTYP,KCDTYP,KOTSQNO,KCDSQNO)

!**** SUBROUTINE BUOCTMAP - MAP BUFR OBSERVATION AND CODE TYPE

!        D. VASILJEVIC    ECMWF    01/09/1994

!     PURPOSE
!     -------

!        MAP BUFR OBSERVATION AND CODE TYPE INTO SEQUENCE NOS.

!**   INTERFACE
!     ---------

!        CALL BUOCTMAP(KOUT ,
!                      CDMAP,KOBTYP,KCDTYP,KOTSQNO,KCDSQNO)
!     WHERE:
!           KOUT    = OUTPUT UNIT
!           CDMAP   = MAP EITHER CMA/BUFR INTO SEQUENCE NO. OR THE
!                     OTHER WAY ROUND
!           KOBTYP  = OBS. TYPE
!           KCDTYP  = OBS. CODE TYPE
!           KOTSQNO = OBS. TYPE SEQUENCE NO.
!           KCDSQNO = OBS. CODE TYPE SEQUENCE NO.

!        BUOCTMAP IS CALLED BY

!**   METHOD
!     ------

!        FOR EACH OBS. AND CODE TYPE WITHIN AN OBS. TYPE A SIMPLE 
!     SEQUENCE NO. IS ASSIGNED.

!**   EXTERNALS
!     ---------

!        ENDRUN - ABORT

!**   MODIFICATIONS
!     -------------

!-----------------------------------------------------------------------


      USE YOMBOCTP , ONLY : NBOTLSUR ,NBLSSTSY ,NBLSSTH1 ,NBLSSTSA ,
     &            NBLSSTH2 ,NBLSSTAS ,NBLSSTH3 ,NBOTLSSQ ,NBLSSYSQ ,
     &            NBLSH1SQ ,NBLSSASQ ,NBLSH2SQ ,NBLSASSQ ,NBLSH3SQ ,
     &            NBOTSSUR ,NBSSSTD1 ,NBSSSTAS ,NBSSSTRS ,NBSSSTS1 ,
     &            NBSSSTS2 ,NBSSSTD2 ,NBSSSTD3 ,NBOTSSSQ ,NBSSD1SQ ,
     &            NBSSASSQ ,NBSSRSSQ ,NBSSS1SQ ,NBSSS2SQ ,NBSSD2SQ ,
     &            NBSSD3SQ ,NBOTUPAS ,NBUSSTPI ,NBUSSTPS ,NBUSSTWP ,
     &            NBUSSTTS ,NBUSSTTD ,NBUSSTTM ,NBUSSTTE ,NBOTUPSQ ,
     &            NBUSPISQ ,NBUSPSSQ ,NBUSWPSQ ,NBUSTSSQ ,NBUSTDSQ ,
     &            NBUSTMSQ ,NBUSTESQ ,NBOTSATS ,NBSSTHT1 ,NBSSTHT2 ,
     &            NBSSTHT3 ,NBSSTHT4 ,NBSSTPAO ,NBSSTSLT ,NBSSTSPW ,
     &            NBSSTSHT ,NBSSTSME ,NBSSTTLT ,NBSSTTPW ,NBSSTTHT ,
     &            NBSSTTME ,NBOTSMSQ ,NBSHT1SQ ,NBSHT2SQ ,NBSHT3SQ ,
     &            NBSHT4SQ ,NBSPAOSQ ,NBSSLTSQ ,NBSSPWSQ ,NBSSHTSQ ,
     &            NBSSMESQ ,NBSTLTSQ ,NBSTPWSQ ,NBSTHTSQ ,NBSTMESQ ,
     &            NBOTAIRE ,NBAISTAI ,NBAISTCO ,NBAISTAM ,NBAISTAC ,
     &            NBOTAISQ ,NBAIAISQ ,NBAICOSQ ,NBAIAMSQ ,NBAIACSQ ,
     &            NBOTSATO ,NBSOSTTW ,NBSOSTWO ,NBSOSTT1 ,NBSOSTT2 ,
     &            NBOTSBSQ ,NBSOTWSQ ,NBSOWOSQ ,NBSOT1SQ ,NBSOT2SQ ,
     &            NBSOST86 ,NBSO86SQ ,NBSOST87 ,NBSO87SQ ,NBOTERS1
      USE YOMBOCTP , ONLY :
     &            NBERST01 ,NBERST02 ,NBERST03 ,NBOTERSQ ,NBER01SQ ,
     &            NBER02SQ ,NBER03SQ ,NBOTPAOB ,NBPAST01 ,NBOTPASQ ,
     &            NBPA01SQ ,NBUSSTTR ,NBUSTRSQ ,NBUSSTRS ,NBUSRSSQ ,
     &            NBSSTHT5 ,NBSHT5SQ ,NBSSSTTR ,NBSSTRSQ ,NBSSSTTI ,
     &            NBSSTISQ

#include "implic.h"
      CHARACTER*(*)
     & CDMAP
!*
!-----------------------------------------------------------------------

!        2.       MAP BUFR OBS. AND CODE TYPE INTO SEQUENCE NO.
!                 ---------------------------------------------

      IF(CDMAP.EQ.'CODETOSQ'  )                 THEN

!*          2.1    LAND SURFACE

        IF(KOBTYP.EQ.NBOTLSUR)                    THEN
          KOTSQNO = NBOTLSSQ

!*          2.1.1  SYNOP (NORMAL)

          IF(KCDTYP.EQ.NBLSSTSY)                 THEN
            KCDSQNO = NBLSSYSQ

!*          2.1.2  SYNOP (HIGH LEVEL) ; INVENTED

          ELSEIF(KCDTYP.EQ.NBLSSTH1)            THEN
            KCDSQNO = NBLSH1SQ

!*          2.1.3  ABBREVIATED SYNOP (NORMAL)

          ELSEIF(KCDTYP.EQ.NBLSSTSA)            THEN
            KCDSQNO = NBLSSASQ

!*          2.1.4  ABBREVIATED SYNOP (HIGH LEVEL) ; INVENTED

          ELSEIF(KCDTYP.EQ.NBLSSTH2)            THEN
            KCDSQNO = NBLSH2SQ

!*          2.1.5  AUTOMATIC LAND SYNOP (NORMAL)

          ELSEIF(KCDTYP.EQ.NBLSSTAS)            THEN
            KCDSQNO = NBLSASSQ

!*          2.1.6  AUTOMATIC LAND SYNOP (HIGH LEVEL) ; INVENTED

          ELSEIF(KCDTYP.EQ.NBLSSTH3)            THEN
            KCDSQNO = NBLSH3SQ

!*          2.1.7  NOT KNOWN SUBTYPE

          ELSE
            WRITE(KOUT,'(''0ERROR IN SUBROUTINE BUOCTMAP'')')
            WRITE(KOUT,'('' UNKNOWN BUFR SUBTYPE'')')
            WRITE(KOUT,'('' BUFR TYPE   :'',I10)') KOBTYP
            WRITE(KOUT,'('' BUFR SUBTYPE:'',I10)') KCDTYP
            CALL ENDRUN
          ENDIF

!*          2.2    SEA SURFACE

        ELSEIF(KOBTYP.EQ.NBOTSSUR)               THEN
          KOTSQNO = NBOTSSSQ

!*          2.2.1  DRIBU 1

          IF(KCDTYP.EQ.NBSSSTD1)                     THEN
            KCDSQNO = NBSSD1SQ

!*          2.2.2  AUTOMATIC SHIP

          ELSEIF(KCDTYP.EQ.NBSSSTAS)                THEN
            KCDSQNO = NBSSASSQ

!*          2.2.3  REDUCED SHIP

          ELSEIF(KCDTYP.EQ.NBSSSTRS)                THEN
            KCDSQNO = NBSSRSSQ

!*          2.2.4  SHIP 1

          ELSEIF(KCDTYP.EQ.NBSSSTS1)                THEN
            KCDSQNO = NBSSS1SQ

!*          2.2.5  SHIP 2

          ELSEIF(KCDTYP.EQ.NBSSSTS2)                THEN
            KCDSQNO = NBSSS2SQ

!*          2.2.6  SHIP 3 (BATHY)

          ELSEIF(KCDTYP.EQ.NBSSSTD2)                THEN
            KCDSQNO = NBSSD2SQ

!*          2.2.7  SHIP 4 (TESAC)

          ELSEIF(KCDTYP.EQ.NBSSSTD3)                THEN
            KCDSQNO = NBSSD3SQ

!*          2.2.8  NOT KNOWN SUBTYPE

          ELSE
            WRITE(KOUT,'(''0ERROR IN SUBROUTINE BUOCTMAP'')')
            WRITE(KOUT,'('' UNKNOWN BUFR SUBTYPE'')')
            WRITE(KOUT,'('' BUFR TYPE   :'',I10)') KOBTYP
            WRITE(KOUT,'('' BUFR SUBTYPE:'',I10)') KCDTYP
            CALL ENDRUN
          ENDIF

!*          2.3    UPPER AIR SOUNDINGS

        ELSEIF(KOBTYP.EQ.NBOTUPAS)               THEN
          KOTSQNO = NBOTUPSQ

!*          2.3.1  PILOT

          IF(KCDTYP.EQ.NBUSSTPI)                    THEN
            KCDSQNO = NBUSPISQ

!*          2.3.2  PILOT SHIP

          ELSEIF(KCDTYP.EQ.NBUSSTPS)               THEN
            KCDSQNO = NBUSPSSQ

!*          2.3.3  WIND PROFILERS

          ELSEIF(KCDTYP.EQ.NBUSSTWP)               THEN
            KCDSQNO = NBUSWPSQ

!*          2.3.4  TEMP SHIP

          ELSEIF(KCDTYP.EQ.NBUSSTTS)               THEN
            KCDSQNO = NBUSTSSQ

!*          2.3.5  TEMP DROP SONDE

          ELSEIF(KCDTYP.EQ.NBUSSTTD)               THEN
            KCDSQNO = NBUSTDSQ

!*          2.3.6  MOBILE TEMP

          ELSEIF(KCDTYP.EQ.NBUSSTTM)               THEN
            KCDSQNO = NBUSTMSQ

!*          2.3.7  TEMP

          ELSEIF(KCDTYP.EQ.NBUSSTTE)               THEN
            KCDSQNO = NBUSTESQ

!*          2.3.8  ROCOB TEMP

          ELSEIF(KCDTYP.EQ.NBUSSTTR)               THEN
            KCDSQNO = NBUSTRSQ

!*          2.3.9  SHIP ROCOB TEMP

          ELSEIF(KCDTYP.EQ.NBUSSTRS)               THEN
            KCDSQNO = NBUSRSSQ

!*          2.3.10 NOT KNOWN SUBTYPE

          ELSE
            WRITE(KOUT,'(''0ERROR IN SUBROUTINE BUOCTMAP'')')
            WRITE(KOUT,'('' UNKNOWN BUFR SUBTYPE'')')
            WRITE(KOUT,'('' BUFR TYPE   :'',I10)') KOBTYP
            WRITE(KOUT,'('' BUFR SUBTYPE:'',I10)') KCDTYP
            CALL ENDRUN
          ENDIF

!*          2.4    SATELLITE SOUNDINGS

        ELSEIF(KOBTYP.EQ.NBOTSATS)               THEN
          KOTSQNO = NBOTSMSQ

!*          2.4.1  HIGH RESOLUTION TOVS


!*          2.4.1.1STANDARD TOVS

          IF(KCDTYP.EQ.NBSSTHT1)                    THEN
            KCDSQNO = NBSHT1SQ
          ELSEIF(KCDTYP.EQ.NBSSTHT2)               THEN
            KCDSQNO = NBSHT2SQ

!*          2.4.1.2RTOVS

          ELSEIF(KCDTYP.EQ.NBSSTHT3)               THEN
            KCDSQNO = NBSHT3SQ

!*          2.4.1.3ATOVS

          ELSEIF(KCDTYP.EQ.NBSSTHT4)               THEN
            KCDSQNO = NBSHT4SQ
          ELSEIF(KCDTYP.EQ.NBSSTHT5)               THEN
            KCDSQNO = NBSHT5SQ

!*          2.4.1.4TRMM

          ELSEIF(KCDTYP.EQ.NBSSSTTR)               THEN
            KCDSQNO = NBSSTRSQ

!*          2.4.1.5TMI

          ELSEIF(KCDTYP.EQ.NBSSSTTI)               THEN
            KCDSQNO = NBSSTISQ

!*          2.4.2  PAOB

          ELSEIF(KCDTYP.EQ.NBSSTPAO)               THEN
            KCDSQNO = NBSPAOSQ

!*          2.4.3  SATEM, LOW LEVEL TEMPERATURES

          ELSEIF(KCDTYP.EQ.NBSSTSLT)               THEN
            KCDSQNO = NBSSLTSQ

!*          2.4.4  SATEM, PWC

          ELSEIF(KCDTYP.EQ.NBSSTSPW)               THEN
            KCDSQNO = NBSSPWSQ

!*          2.4.5  SATEM, HIGH LEVEL TEMPERATURES

          ELSEIF(KCDTYP.EQ.NBSSTSHT)               THEN
            KCDSQNO = NBSSHTSQ

!*          2.4.6  MERGED SATEM

          ELSEIF(KCDTYP.EQ.NBSSTSME)               THEN
            KCDSQNO = NBSSMESQ

!*          2.4.7  250KM TOVS, LOW LEVEL TEMPERATURES

          ELSEIF(KCDTYP.EQ.NBSSTTLT)               THEN
            KCDSQNO = NBSTLTSQ

!*          2.4.8  250KM TOVS, PWC

          ELSEIF(KCDTYP.EQ.NBSSTTPW)               THEN
            KCDSQNO = NBSTPWSQ

!*          2.4.9  250KM TOVS, HIGH LEVEL TEMPERATURES

          ELSEIF(KCDTYP.EQ.NBSSTTHT)               THEN
            KCDSQNO = NBSTHTSQ

!*          2.4.10 MERGED 250KM TOVS

          ELSEIF(KCDTYP.EQ.NBSSTTME)               THEN
            KCDSQNO = NBSTMESQ

!*          2.4.11 NOT KNOWN SUBTYPE

          ELSE
            WRITE(KOUT,'(''0ERROR IN SUBROUTINE BUOCTMAP'')')
            WRITE(KOUT,'('' UNKNOWN BUFR SUBTYPE'')')
            WRITE(KOUT,'('' BUFR TYPE   :'',I10)') KOBTYP
            WRITE(KOUT,'('' BUFR SUBTYPE:'',I10)') KCDTYP
            CALL ENDRUN
          ENDIF

!*          2.5    AIREPS

        ELSEIF(KOBTYP.EQ.NBOTAIRE)               THEN
          KOTSQNO = NBOTAISQ

!*          2.5.1  AIREP

          IF(KCDTYP.EQ.NBAISTAI)                    THEN
            KCDSQNO = NBAIAISQ

!*          2.5.2  COLBA

          ELSEIF(KCDTYP.EQ.NBAISTCO)               THEN
            KCDSQNO = NBAICOSQ

!*          2.5.3  AMDAR

          ELSEIF(KCDTYP.EQ.NBAISTAM)               THEN
            KCDSQNO = NBAIAMSQ

!*          2.5.4  ACARS

          ELSEIF(KCDTYP.EQ.NBAISTAC)               THEN
            KCDSQNO = NBAIACSQ

!*          2.5.5  NOT KNOWN SUBTYPE

          ELSE
            WRITE(KOUT,'(''0ERROR IN SUBROUTINE BUOCTMAP'')')
            WRITE(KOUT,'('' UNKNOWN BUFR SUBTYPE'')')
            WRITE(KOUT,'('' BUFR TYPE   :'',I10)') KOBTYP
            WRITE(KOUT,'('' BUFR SUBTYPE:'',I10)') KCDTYP
            CALL ENDRUN
          ENDIF

!*          2.6    SATOBS

        ELSEIF(KOBTYP.EQ.NBOTSATO)               THEN   
          KOTSQNO = NBOTSBSQ

!*          2.6.1  TEMPERATURE+WIND SATOBS

          IF(KCDTYP.EQ.NBSOSTTW)                    THEN
            KCDSQNO = NBSOTWSQ

!*          2.6.2  WIND ONLY SATOBS

          ELSEIF(KCDTYP.EQ.NBSOSTWO)               THEN
            KCDSQNO = NBSOWOSQ

!*          2.6.3  TEMPERATURE ONLY SATOB 1

          ELSEIF(KCDTYP.EQ.NBSOSTT1)               THEN
            KCDSQNO = NBSOT1SQ

!*          2.6.4  TEMPERATURE ONLY SATOB 2

          ELSEIF(KCDTYP.EQ.NBSOSTT2)               THEN
            KCDSQNO = NBSOT2SQ

!*          2.6.5  HIGH RESOLUTION VIS WIND SATOB

          ELSEIF(KCDTYP.EQ.NBSOST86)               THEN
            KCDSQNO = NBSO86SQ

!*          2.6.6  AMV SATOB

          ELSEIF(KCDTYP.EQ.NBSOST87)               THEN
            KCDSQNO = NBSO87SQ

!*          2.6.6  NOT KNOWN SUBTYPE

          ELSE
            WRITE(KOUT,'(''0ERROR IN SUBROUTINE BUOCTMAP'')')
            WRITE(KOUT,'('' UNKNOWN BUFR SUBTYPE'')')
            WRITE(KOUT,'('' BUFR TYPE   :'',I10)') KOBTYP
            WRITE(KOUT,'('' BUFR SUBTYPE:'',I10)') KCDTYP
            CALL ENDRUN
          ENDIF

!*          2.7    ERS-1/SSMI

        ELSEIF(KOBTYP.EQ.NBOTERS1)               THEN
          KOTSQNO = NBOTERSQ

!*          2.7.1  ERS-1

          IF(KCDTYP.EQ.NBERST01)                    THEN
            KCDSQNO = NBER01SQ

!*          2.7.2  ERS-1

          ELSEIF(KCDTYP.EQ.NBERST02)               THEN
            KCDSQNO = NBER02SQ

!*          2.7.3  SSMI

          ELSEIF(KCDTYP.EQ.NBERST03)               THEN
            KCDSQNO = NBER03SQ

!*          2.7.4  NOT KNOWN SUBTYPE

          ELSE
            WRITE(KOUT,'(''0ERROR IN SUBROUTINE BUOCTMAP'')')
            WRITE(KOUT,'('' UNKNOWN BUFR SUBTYPE'')')
            WRITE(KOUT,'('' BUFR TYPE   :'',I10)') KOBTYP
            WRITE(KOUT,'('' BUFR SUBTYPE:'',I10)') KCDTYP
            CALL ENDRUN
          ENDIF

!*          2.8    PAOB

        ELSEIF(KOBTYP.EQ.NBOTPAOB)               THEN
          KOTSQNO = NBOTPASQ

!*          2.8.1  PAOB

          IF(KCDTYP.EQ.NBPAST01)                    THEN
            KCDSQNO = NBPA01SQ

!*          2.8.2  NOT KNOWN SUBTYPE

          ELSE
            WRITE(KOUT,'(''0ERROR IN SUBROUTINE BUOCTMAP'')')
            WRITE(KOUT,'('' UNKNOWN BUFR SUBTYPE'')')
            WRITE(KOUT,'('' BUFR TYPE   :'',I10)') KOBTYP
            WRITE(KOUT,'('' BUFR SUBTYPE:'',I10)') KCDTYP
            CALL ENDRUN
          ENDIF

!*          2.9    NOT KNOWN BUFR TYPE

        ELSE
          WRITE(KOUT,'(''0ERROR IN SUBROUTINE BUOCTMAP'')')
          WRITE(KOUT,'('' UNKNOWN BUFR TYPE'')')
          WRITE(KOUT,'('' BUFR TYPE   :'',I10)') KOBTYP
          WRITE(KOUT,'('' BUFR SUBTYPE:'',I10)') KCDTYP
          CALL ENDRUN
        ENDIF
!*
!-----------------------------------------------------------------------

!        4.       MAP SEQUENCE NO. INTO BUFR OBS. AND CODE TYPE
!                 ---------------------------------------------

      ELSEIF(CDMAP.EQ.'SQTOCODE'  )             THEN

!*          4.1    LAND SURFACE

        IF(KOTSQNO.EQ.NBOTLSSQ)                    THEN
          KOBTYP  = NBOTLSUR

!*          4.1.1  SYNOP (NORMAL)

          IF(KCDSQNO.EQ.NBLSSYSQ)                THEN
            KCDTYP = NBLSSTSY

!*          4.1.2  SYNOP (HIGH LEVEL) ; INVENTED

          ELSEIF(KCDSQNO.EQ.NBLSH1SQ)           THEN
            KCDTYP = NBLSSTH1

!*          4.1.3  ABBREVIATED SYNOP (NORMAL)

          ELSEIF(KCDSQNO.EQ.NBLSSASQ)           THEN
            KCDTYP = NBLSSTSA

!*          4.1.4  ABBREVIATED SYNOP (HIGH LEVEL) ; INVENTED

          ELSEIF(KCDSQNO.EQ.NBLSH2SQ)           THEN
            KCDTYP = NBLSSTH2

!*          4.1.5  AUTOMATIC LAND SYNOP (NORMAL)

          ELSEIF(KCDSQNO.EQ.NBLSASSQ)           THEN
            KCDTYP = NBLSSTAS

!*          4.1.6  AUTOMATIC LAND SYNOP (HIGH LEVEL) ; INVENTED

          ELSEIF(KCDSQNO.EQ.NBLSH3SQ)           THEN
            KCDTYP = NBLSSTH3

!*          4.1.7  NOT KNOWN SUBTYPE SEQUENCE NUMBER

          ELSE
            WRITE(KOUT,'(''0ERROR IN SUBROUTINE BUOCTMAP'')')
            WRITE(KOUT,'('' UNKNOWN BUFR LAND SURFACE SUBTYPE'',
     &       '' SEQUENCE NUMBER'')')
            WRITE(KOUT,'('' SUBTYPE SQ. NO.:'',I10)') KCDSQNO
            CALL ENDRUN
          ENDIF

!*          4.2    SEA SURFACE

        ELSEIF(KOTSQNO.EQ.NBOTSSSQ)              THEN
          KOBTYP = NBOTSSUR

!*          4.2.1  DRIBU 1

          IF(KCDSQNO.EQ.NBSSD1SQ)                    THEN
            KCDTYP = NBSSSTD1

!*          4.2.2  AUTOMATIC SHIP

          ELSEIF(KCDSQNO.EQ.NBSSASSQ)               THEN
            KCDTYP = NBSSSTAS

!*          4.2.3  REDUCED SHIP

          ELSEIF(KCDSQNO.EQ.NBSSRSSQ)               THEN
            KCDTYP = NBSSSTRS

!*          4.2.4  SHIP 1

          ELSEIF(KCDSQNO.EQ.NBSSS1SQ)               THEN
            KCDTYP = NBSSSTS1

!*          4.2.5  SHIP 2

          ELSEIF(KCDSQNO.EQ.NBSSS2SQ)               THEN 
            KCDTYP = NBSSSTS2

!*          4.2.6  SHIP 3 (BATHY)

          ELSEIF(KCDSQNO.EQ.NBSSD2SQ)               THEN
            KCDTYP = NBSSSTD2

!*          4.2.7  SHIP 4 (TESAC)

          ELSEIF(KCDSQNO.EQ.NBSSD3SQ)               THEN
            KCDTYP = NBSSSTD3

!*          4.2.8  NOT KNOWN SUBTYPE SEQUENCE NUMBER

          ELSE
            WRITE(KOUT,'(''0ERROR IN SUBROUTINE BUOCTMAP'')')
            WRITE(KOUT,'('' UNKNOWN BUFR SEA SURFACE SUBTYPE'',
     &       '' SEQUENCE NUMBER'')')
            WRITE(KOUT,'('' SUBTYPE SQ. NO.:'',I10)') KCDSQNO
            CALL ENDRUN
          ENDIF

!*          4.3    UPPER AIR SOUNDINGS

        ELSEIF(KOTSQNO.EQ.NBOTUPSQ)              THEN
          KOBTYP = NBOTUPAS

!*          4.3.1  PILOT

          IF(KCDSQNO.EQ.NBUSPISQ)                   THEN
            KCDTYP = NBUSSTPI

!*          4.3.2  PILOT SHIP

          ELSEIF(KCDSQNO.EQ.NBUSPSSQ)              THEN
            KCDTYP = NBUSSTPS

!*          4.3.3  WIND PROFILERS

          ELSEIF(KCDSQNO.EQ.NBUSWPSQ)              THEN
            KCDTYP = NBUSSTWP

!*          4.3.4  TEMP SHIP

          ELSEIF(KCDSQNO.EQ.NBUSTSSQ)              THEN
            KCDTYP = NBUSSTTS

!*          4.3.5  TEMP DROP SONDE

          ELSEIF(KCDSQNO.EQ.NBUSTDSQ)              THEN
            KCDTYP = NBUSSTTD

!*          4.3.6  MOBILE TEMP

          ELSEIF(KCDSQNO.EQ.NBUSTMSQ)              THEN
            KCDTYP = NBUSSTTM

!*          4.3.7  TEMP

          ELSEIF(KCDSQNO.EQ.NBUSTESQ)              THEN
            KCDTYP = NBUSSTTE

!*          4.3.8  ROCOB TEMP

          ELSEIF(KCDSQNO.EQ.NBUSTRSQ)              THEN
            KCDTYP = NBUSSTTR

!*          4.3.9  SHIP ROCOB TEMP

          ELSEIF(KCDSQNO.EQ.NBUSRSSQ)              THEN
            KCDTYP = NBUSSTRS

!*          4.3.10 NOT KNOWN SUBTYPE SEQUENCE NUMBER

          ELSE
            WRITE(KOUT,'(''0ERROR IN SUBROUTINE BUOCTMAP'')')
            WRITE(KOUT,'('' UNKNOWN BUFR UPPERAIR SOUNDING'',
     &       '' SUBTYPE SEQUENCE NUMBER'')')
            WRITE(KOUT,'('' SUBTYPE SQ. NO.:'',I10)') KCDSQNO
            CALL ENDRUN
          ENDIF

!*          4.4    SATELLITE SOUNDINGS

        ELSEIF(KOTSQNO.EQ.NBOTSMSQ)              THEN
          KOBTYP = NBOTSATS

!*          4.4.1  HIGH RESOLUTION TOVS


!*          4.4.1.1STANDARD TOVS

          IF(KCDSQNO.EQ.NBSHT1SQ)                   THEN
            KCDTYP = NBSSTHT1
          ELSEIF(KCDSQNO.EQ.NBSHT2SQ)              THEN
            KCDTYP = NBSSTHT2

!*          4.4.1.2RTOVS

          ELSEIF(KCDSQNO.EQ.NBSHT3SQ)              THEN
            KCDTYP = NBSSTHT3

!*          4.4.3.3ATOVS

          ELSEIF(KCDSQNO.EQ.NBSHT4SQ)              THEN
            KCDTYP = NBSSTHT4
          ELSEIF(KCDSQNO.EQ.NBSHT5SQ)              THEN
            KCDTYP = NBSSTHT5

!*          4.4.3.4TRMM

          ELSEIF(KCDSQNO.EQ.NBSSTRSQ)              THEN
            KCDTYP = NBSSSTTR

!*          4.4.3.4TRMM

          ELSEIF(KCDSQNO.EQ.NBSSTISQ)              THEN
            KCDTYP = NBSSSTTI

!*          4.4.2  PAOB

          ELSEIF(KCDSQNO.EQ.NBSPAOSQ)              THEN
            KCDTYP = NBSSTPAO

!*          4.4.3  SATEM, LOW LEVEL TEMPERATURES

          ELSEIF(KCDSQNO.EQ.NBSSLTSQ)              THEN
            KCDTYP = NBSSTSLT

!*          4.4.4  SATEM, PWC

          ELSEIF(KCDSQNO.EQ.NBSSPWSQ)              THEN
            KCDTYP = NBSSTSPW

!*          4.4.5  SATEM, HIGH LEVEL TEMPERATURES

          ELSEIF(KCDSQNO.EQ.NBSSHTSQ)              THEN
            KCDTYP = NBSSTSHT

!*          4.4.6  MERGED SATEM

          ELSEIF(KCDSQNO.EQ.NBSSMESQ)              THEN
            KCDTYP = NBSSTSME

!*          4.4.7  250KM TOVS, LOW LEVEL TEMPERATURES

          ELSEIF(KCDSQNO.EQ.NBSTLTSQ)              THEN
            KCDTYP = NBSSTTLT

!*          4.4.8  250KM TOVS, PWC

          ELSEIF(KCDSQNO.EQ.NBSTPWSQ)              THEN
            KCDTYP = NBSSTTPW

!*          4.4.9  250KM TOVS, HIGH LEVEL TEMPERATURES

          ELSEIF(KCDSQNO.EQ.NBSTHTSQ)              THEN
            KCDTYP = NBSSTTHT

!*          4.4.10 MERGED 250KM TOVS

          ELSEIF(KCDSQNO.EQ.NBSTMESQ)              THEN
            KCDTYP = NBSSTTME

!*          4.4.11 NOT KNOWN SUBTYPE SEQUENCE NUMBER

          ELSE
            WRITE(KOUT,'(''0ERROR IN SUBROUTINE BUOCTMAP'')')
            WRITE(KOUT,'('' UNKNOWN BUFR SATELLITE SOUNDING'',
     &       '' SUBTYPE SEQUENCE NUMBER'')')
            WRITE(KOUT,'('' SUBTYPE SQ. NO.:'',I10)') KCDSQNO
            CALL ENDRUN
          ENDIF

!*          4.5    AIREPS

        ELSEIF(KOTSQNO.EQ.NBOTAISQ)         THEN
          KOBTYP = NBOTAIRE

!*          4.5.1  AIREP

          IF(KCDSQNO.EQ.NBAIAISQ)              THEN
            KCDTYP = NBAISTAI

!*          4.5.2  COLBA

          ELSEIF(KCDSQNO.EQ.NBAICOSQ)         THEN
            KCDTYP = NBAISTCO

!*          4.5.3  AMDAR

          ELSEIF(KCDSQNO.EQ.NBAIAMSQ)         THEN
            KCDTYP = NBAISTAM

!*          4.5.4  ACARS

          ELSEIF(KCDSQNO.EQ.NBAIACSQ)         THEN
            KCDTYP = NBAISTAC

!*          4.5.5  NOT KNOWN SUBTYPE SEQUENCE NUMBER

          ELSE
            WRITE(KOUT,'(''0ERROR IN SUBROUTINE BUOCTMAP'')')
            WRITE(KOUT,'('' UNKNOWN BUFR AIREPS'',
     &       '' SUBTYPE SEQUENCE NUMBER'')')
            WRITE(KOUT,'('' SUBTYPE SQ. NO.:'',I10)') KCDSQNO
            CALL ENDRUN
          ENDIF

!*          4.6    SATOBS

        ELSEIF(KOTSQNO.EQ.NBOTSBSQ)              THEN
          KOBTYP = NBOTSATO

!*          4.6.1  TEMPERATURE+WIND SATOBS

          IF(KCDSQNO.EQ.NBSOTWSQ)                THEN
            KCDTYP = NBSOSTTW

!*          4.6.2  WIND ONLY SATOBS

          ELSEIF(KCDSQNO.EQ.NBSOWOSQ)              THEN
            KCDTYP = NBSOSTWO

!*          4.6.3  TEMPERATURE ONLY SATOB 1

          ELSEIF(KCDSQNO.EQ.NBSOT1SQ)              THEN
            KCDTYP = NBSOSTT1

!*          4.6.4  TEMPERATURE ONLY SATOB 2

          ELSEIF(KCDSQNO.EQ.NBSOT2SQ)              THEN
            KCDTYP = NBSOSTT2

!*          4.6.5  HIGH RESOLUTION VIS WIND SATOB

          ELSEIF(KCDSQNO.EQ.NBSO86SQ)              THEN
            KCDTYP = NBSOST86

!*          4.6.6  AMV SATOB

          ELSEIF(KCDSQNO.EQ.NBSO87SQ)              THEN
            KCDTYP = NBSOST87

!*          4.6.6  NOT KNOWN SUBTYPE SEQUENCE NUMBER

          ELSE
            WRITE(KOUT,'(''0ERROR IN SUBROUTINE BUOCTMAP'')')
            WRITE(KOUT,'('' UNKNOWN BUFR SATOBS'',
     &       '' SUBTYPE SEQUENCE NUMBER'')')
            WRITE(KOUT,'('' SUBTYPE SQ. NO.:'',I10)') KCDSQNO
            CALL ENDRUN
          ENDIF

!*          4.7    ERS-1/SSMI

        ELSEIF(KOTSQNO.EQ.NBOTERSQ)              THEN 
          KOBTYP = NBOTERS1

!*          4.7.1  ERS-1

          IF(KCDSQNO.EQ.NBER01SQ)                   THEN
            KCDTYP = NBERST01

!*          4.7.2  ERS-1

          ELSEIF(KCDSQNO.EQ.NBER02SQ)              THEN
            KCDTYP = NBERST02

!*          4.7.3  SSMI

          ELSEIF(KCDSQNO.EQ.NBER03SQ)              THEN
            KCDTYP = NBERST03

!*          4.7.4  NOT KNOWN SUBTYPE SEQUENCE NUMBER

          ELSE
            WRITE(KOUT,'(''0ERROR IN SUBROUTINE BUOCTMAP'')')
            WRITE(KOUT,'('' UNKNOWN BUFR ERS-1/SSMI'',
     &       '' SUBTYPE SEQUENCE NUMBER'')')
            WRITE(KOUT,'('' SUBTYPE SQ. NO.:'',I10)') KCDSQNO
            CALL ENDRUN
          ENDIF

!*          4.8    PAOB

        ELSEIF(KOTSQNO.EQ.NBOTPASQ)             THEN
          KOBTYP = NBOTPAOB

!*          4.8.1  PAOB

          IF(KCDSQNO.EQ.NBPA01SQ)                  THEN
            KCDTYP = NBPAST01

!*          4.8.2  NOT KNOWN SUBTYPE SEQUENCE NO.

          ELSE
            WRITE(KOUT,'(''0ERROR IN SUBROUTINE BUOCTMAP'')')
            WRITE(KOUT,'('' UNKNOWN BUFR PAOB'',
     &       '' SUBTYPE SEQUENCE NUMBER'')')
            WRITE(KOUT,'('' SUBTYPE SQ. NO.:'',I10)') KCDSQNO
            CALL ENDRUN
          ENDIF

!*          4.9    NOT KNOWN BUFR TYPE SEQUENCE NO.

        ELSE
          WRITE(KOUT,'(''0ERROR IN SUBROUTINE BUOCTMAP'')')
          WRITE(KOUT,'('' UNKNOWN BUFR TYPE'',
     &     '' SEQUENCE NUMBER'')')
          WRITE(KOUT,'('' TYPE SQ. NO.:'',I10)') KOTSQNO
          CALL ENDRUN
        ENDIF
!*
!-----------------------------------------------------------------------

!        5.       UNKNOWN MAPPING TYPE
!                 --------------------

      ELSE
        WRITE(KOUT,'(''0ERROR IN SUBROUTINE BUOCTMAP'')')
        WRITE(KOUT,'('' UNKNOWN MAPPING TYPE'')')
        WRITE(KOUT,'('' MAPPING TYPE:'',A)') CDMAP
        CALL ENDRUN
      ENDIF
!*
!-----------------------------------------------------------------------

!        6.       RETURN
!                 ------

      RETURN
      END SUBROUTINE BUOCTMAP
