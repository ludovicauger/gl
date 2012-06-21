      SUBROUTINE SSMIOHD(KOBTYP ,KCDTYP  ,KOBSQNO ,KCDSQNO,
     &                   KHEADER,PHEADER ,KHEADERL,
     &                   KINSPEC,KREVENT2,
     &                   PORBNO ,PSCANLN ,PPNASCA ,PTOSUR  ,PVERSG ,
     &                   PZENITA,
     &                   PLAT1  ,PLON1   ,PTIMQ1  ,PDATE1  ,PTIME1 ,
     &                   PTOSUR1,PVERSG1 ,PBRT11  ,PBRT12  ,
     &                   PLAT2  ,PLON2   ,PTIMQ2  ,PDATE2  ,PTIME2 ,
     &                   PTOSUR2,PVERSG2 ,PBRT21  ,PBRT22  ,
     &                   PLAT3  ,PLON3   ,PTIMQ3  ,PDATE3  ,PTIME3 ,
     &                   PTOSUR3,PVERSG3 ,PBRT31  ,PBRT32           )

!**** SUBROUTINE SSMIOHD - FILL UP CMA'S SSMI/TRMM REPORT HEADER

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        STORE CMA SSMI/TRMM REPORT'S HEADER VALUES.

!**   INTERFACE
!     ---------

!        CALL SSMIOHD(KOBTYP  ,KCDTYP  ,KOBSQNO ,KCDSQNO,
!                     KHEADER ,PHEADER ,KHEADERL,
!                     KINSPEC ,KREVENT2,
!                     PORBNO  ,PSCANLN ,PPNASCA ,PTOSUR  ,PVERSG ,
!                     PZENITA,
!                     PLAT1   ,PLON1   ,PTIMQ1  ,KDATE1  ,KTIME1 ,
!                     PTOSUR1 ,PVERSG1 ,PBRT11  ,PBRT12  ,
!                     PLAT2   ,PLON2   ,PTIMQ2  ,KDATE2  ,KTIME2 ,
!                     PTOSUR2 ,PVERSG2 ,PBRT21  ,PBRT22  ,
!                     PLAT3   ,PLON3   ,PTIMQ3  ,KDATE3  ,KTIME3 ,
!                     PTOSUR3 ,PVERSG3 ,PBRT31  ,PBRT32           )
!     WHERE:
!           KOBTYP  = OBS. TYPE
!           KCDTYP  = CODE TYPE
!           KOBSQNO = OBS. TYPE SQ. NO.
!           KCDSQNO = CODE TYPE SQ. NO.
!           KHEADER = REPORT'S HEADER ARRAY
!           PHEADER = REPORT'S HEADER ARRAY
!           KHEADERL= REPORT'S HEADER ARRAY LENGTH
!           KINSPEC = INSTRUMENT SPECIFICATION
!           KREVENT2= REP. EVENTS (PART 2)
!           PORBNO  = ORBIT NO.
!           PSCANLN = SCAN LINE NO.
!           PPNASCA = POSITION NO. ALONG SCAN
!           PTOSUR  = TYPE OF SURFACE
!           PVERSG  = VERTICAL SIGNIFICANCE
!           PZENITA = ZENITH ANGLE
!           PLAT1   = EXTRA POINT 1 LAT
!           PLON1   = EXTRA POINT 1 LON
!           PTIMQ1  = EXTRA TIME 1 TIME QUOLIFIER
!           PDATE1  = EXTRA TIME 1 DATE
!           PTIME2  = EXTRA TIME 1 TIME
!           PTOSUR1 = EXTRA POINT 1 TYPE OF SURFACE
!           PVERSG1 = EXTRA POINT 1 VERTICAL SIGNIFICANCE
!           PBRT11  = EXTRA POINT 1 BRIGHTNESS TEMPERATURE 1
!           PBRT12  = EXTRA POINT 1 BRIGHTNESS TEMPERATURE 2
!           PLAT2   = EXTRA POINT 2 LAT
!           PLON2   = EXTRA POINT 2 LON
!           PTIMQ2  = EXTRA TIME 2 TIME QUOLIFIER
!           PDATE2  = EXTRA TIME 2 DATE
!           PTIME2  = EXTRA TIME 2 TIME
!           PTOSUR2 = EXTRA POINT 2 TYPE OF SURFACE
!           PVERSG2 = EXTRA POINT 2 VERTICAL SIGNIFICANCE
!           PBRT21  = EXTRA POINT 2 BRIGHTNESS TEMPERATURE 1
!           PBRT22  = EXTRA POINT 2 BRIGHTNESS TEMPERATURE 2
!           PLAT3   = EXTRA POINT 3 LAT
!           PLON3   = EXTRA POINT 3 LON
!           PTIMQ3  = EXTRA TIME 3 TIME QUOLIFIER
!           PDATE3  = EXTRA TIME 3 DATE
!           PTIME3  = EXTRA TIME 3 TIME
!           PTOSUR3 = EXTRA POINT 3 TYPE OF SURFACE
!           PVERSG3 = EXTRA POINT 3 VERTICAL SIGNIFICANCE
!           PBRT31  = EXTRA POINT 3 BRIGHTNESS TEMPERATURE 1
!           PBRT32  = EXTRA POINT 3 BRIGHTNESS TEMPERATURE 2

!        SSMIOHD IS CALLED BY SUBROUTINE SSMISIN AND TRMMSIN

!     METHOD
!     ------

!        THE APPROPIRIATE WORDS OF A HEADER ARE FILLED UP.

!     EXTERNALS
!     ---------

!        NONE

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


      USE YOMCMA   , ONLY : LSSMIOH  ,LSSPASS
      USE YOMCMHDR , ONLY : NCMFHL   ,NCMINS   ,NCMREV2  ,NCMORNO  ,
     &            NCMSLNO  ,NCMPNAS  ,NCMTOS   ,NCMVSG   ,NCME1LA  ,
     &            NCME1LO  ,NCME1TQ  ,NCME1DA  ,NCME1TI  ,NCME1TS  ,
     &            NCME1VS  ,NCME1BT1 ,NCME1BT2 ,NCME2LA  ,NCME2LO  ,
     &            NCME2TQ  ,NCME2DA  ,NCME2TI  ,NCME2TS  ,NCME2VS  ,
     &            NCME2BT1 ,NCME2BT2 ,NCME3LA  ,NCME3LO  ,NCME3TQ  ,
     &            NCME3DA  ,NCME3TI  ,NCME3TS  ,NCME3VS  ,NCME3BT1 ,
     &            NCME3BT2 ,NCMZAN
      USE YOMNUMC  , ONLY : RADIANS  ,RTT      ,R2ES     ,R3LES    ,
     &            R3IES    ,R4LES    ,R4IES    ,RTWAT    ,RTICE    ,
     &            EPSMAC

#include "implic.h"
      REAL
     & PHEADER(KHEADERL)

!-----------------------------------------------------------------------

      INTEGER
     & KHEADER(KHEADERL)

!-----------------------------------------------------------------------

#include "stmfun.h"
!*
!-----------------------------------------------------------------------

!        1.             SSMI/TRMM OBSERVATION HEADER (OPTIONAL PART)
!                       --------------------------------------------

      IOFF                  = NCMFHL

!*          1.1         INSTRUMENT SPECIFICATION

      IINSWR                = IOFF + NCMINS(KCDSQNO,KOBSQNO)
      KHEADER(IINSWR )      = KINSPEC

!*          1.2         REPORT's EVENTS 2

      IREV2WR               = IOFF + NCMREV2(KCDSQNO,KOBSQNO)
      KHEADER(IREV2WR)      = KREVENT2

!*          1.3         PASSED ON PARAMETERS

      IF(LSSMIOH)        THEN

!*          1.3.1       GENERAL (MANDATORY) PARAMETERS


!*          1.3.1.1     ORBIT NO.

        PHEADER(IOFF+NCMORNO) = PORBNO

!*          1.3.1.2     SCAN LINE NO.

        PHEADER(IOFF+NCMSLNO) = PSCANLN

!*          1.3.1.3     POSITION NUMBER ALONG SCAN

        PHEADER(IOFF+NCMPNAS) = PPNASCA

!*          1.3.1.4     TYPE OF SURFACE

        PHEADER(IOFF+NCMTOS ) = PTOSUR

!*          1.3.1.5     VERTICAL SIGNIFICANCE

        PHEADER(IOFF+NCMVSG ) = PVERSG

!*          1.3.1.6     ZENITH ANGLE

        PHEADER(IOFF+NCMZAN ) = PZENITA

!*          1.3.2       TRUE PASS ON PARAMETERS

        IF(LSSPASS)        THEN
 
!*          1.3.2.1     EXTRA POINT 1

          PHEADER(IOFF+NCME1LA) = PLAT1
          PHEADER(IOFF+NCME1LO) = PLON1
          PHEADER(IOFF+NCME1TS) = PTOSUR1
          PHEADER(IOFF+NCME1VS) = PVERSG1
          PHEADER(IOFF+NCME1BT1)= PBRT11
          PHEADER(IOFF+NCME1BT2)= PBRT12

!*          1.3.2.2     EXTRA POINT 2

          PHEADER(IOFF+NCME2LA) = PLAT2
          PHEADER(IOFF+NCME2LO) = PLON2
          PHEADER(IOFF+NCME2TS) = PTOSUR2
          PHEADER(IOFF+NCME2VS) = PVERSG2
          PHEADER(IOFF+NCME2BT1)= PBRT21
          PHEADER(IOFF+NCME2BT2)= PBRT22

!*          1.3.2.3     EXTRA POINT 3

          PHEADER(IOFF+NCME3LA) = PLAT3
          PHEADER(IOFF+NCME3LO) = PLON3
          PHEADER(IOFF+NCME3TS) = PTOSUR3
          PHEADER(IOFF+NCME3VS) = PVERSG3
          PHEADER(IOFF+NCME3BT1)= PBRT31
          PHEADER(IOFF+NCME3BT2)= PBRT32

!*          1.3.2.4     EXTRA TIME 1

          PHEADER(IOFF+NCME1TQ) = PTIMQ1
          PHEADER(IOFF+NCME1DA) = PDATE1
          PHEADER(IOFF+NCME1TI) = PTIME1

!*          1.3.2.5     EXTRA TIME 2

          PHEADER(IOFF+NCME2TQ) = PTIMQ2
          PHEADER(IOFF+NCME2DA) = PDATE2
          PHEADER(IOFF+NCME2TI) = PTIME2

!*          1.3.2.6     EXTRA TIME 3

          PHEADER(IOFF+NCME3TQ) = PTIMQ3
          PHEADER(IOFF+NCME3DA) = PDATE3
          PHEADER(IOFF+NCME3TI) = PTIME3
        ENDIF

!*          1.4         THE REST TO BE ADDED (IF ANY) AT RUN TIME)

      ENDIF
!*
!-----------------------------------------------------------------------

!        2.             RETURN
!                       ------

      RETURN
      END SUBROUTINE SSMIOHD
