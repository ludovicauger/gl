      SUBROUTINE SUOBSERR

!**** SUBROUTINE SUOBSERR - OBSERVATION ERRORS

!        D. VASILJEVIC    ECMWF    17/10/1994

!     PURPOSE
!     -------

!        SET OBSERVATION ERROR CONSTANTS

!**   INTERFACE
!     ---------

!        SUOBSERR IS CALLED BY SUBROUTINE MAKECMA

!     METHOD
!     ------

!        SET ALL OBS. ERROR CONSTANTS/PARAMETERS.

!**   EXTERNALS
!     ---------

!        CMOCTMAP- MAP OBS./CODE TYPE

!**   HISTORY
!     -------

!-----------------------------------------------------------------------


      USE YOMCMA   , ONLY : NMXOTP   ,NMXOCT
      USE YOMNUMC  , ONLY : RG       ,RMDI
      USE YOMOERR  , ONLY : NMXESTLV ,NMXESTLY ,NMXEAREA ,OEWIND   ,
     &            OETEMP   ,OEHEIG   ,OECLETH  ,OECLOTH  ,OEMICTH  ,
     &            RHERRY   ,RHERR1   ,RHERR2   ,RHERR3   ,RROUND
      USE YOMCOCTP , ONLY : NSYNOP   ,NSYNCT   ,NSRSCD   ,NATSCD   ,
     &            NSHSCD   ,NABSCD   ,NSHRED   ,NATSHS   ,NAIREP   ,
     &            NAIRCT   ,NAIRCD   ,NSATOB   ,NSABCT   ,NSTBCD   ,
     &            NDRIBU   ,NDRICT   ,NDRBCD   ,NTEMP    ,NTEMCT   ,
     &            NLDTCD   ,NPILOT   ,NPILCT   ,NLDPCD   ,NSATEM   ,
     &            NSAMCT   ,NSTMCD   ,NPAOB    ,NPAOCT   ,NPABCD
      USE YOMIOD   , ONLY : NOUT

#include "implic.h"

!        1.       PRESET
!                 ------


!*          1.1   PRESET ARRAYS

      DO JS2 = 1 , NMXEAREA
        DO JS3 = 1 , NMXOCT
          DO JS4 = 1 , NMXOTP
            DO JS1 = 1 , NMXESTLV
              OEWIND (JS1,JS2,JS3,JS4)  =  RMDI
              OETEMP (JS1,JS2,JS3,JS4)  =  RMDI
              OEHEIG (JS1,JS2,JS3,JS4)  =  RMDI
            ENDDO
            DO JS1 = 1 , NMXESTLY
              OECLETH(JS1,JS2,JS3,JS4)  =  RMDI
              OECLOTH(JS1,JS2,JS3,JS4)  =  RMDI
              OEMICTH(JS1,JS2,JS3,JS4)  =  RMDI
            ENDDO
          ENDDO
        ENDDO
      ENDDO
!*
!-----------------------------------------------------------------------

!        2.       REL. HUM. ERRORS
!                 ----------------


!*          2.1   FIXED REL. HUM. ERRORS

      RHERRY  = 13./100.
      RHERR1  = 17./100.
      RHERR2  = 23./100.
      RHERR3  = 28./100.

!*          2.2   PWC ROUNDING ERROR

      RROUND  =  0.0005
!*
!-----------------------------------------------------------------------

!        3.       OBSERVATION RADIOSONDE WIND ERRORS
!                 ----------------------------------

      CALL CMOCTMAP('CODETOSQ',NOUT,NTEMP ,NLDTCD,IOBT,ICDT)

!*          3.1   ALL AREAS

      DO JAREA = 1,NMXEAREA

!*          3.1.1 ALL CODE TYPES

        DO JCODE = 1,NTEMCT
          OEWIND ( 1,JAREA,JCODE,IOBT)  =  2.30
          OEWIND ( 2,JAREA,JCODE,IOBT)  =  2.30
          OEWIND ( 3,JAREA,JCODE,IOBT)  =  2.50
          OEWIND ( 4,JAREA,JCODE,IOBT)  =  3.00
          OEWIND ( 5,JAREA,JCODE,IOBT)  =  3.50
          OEWIND ( 6,JAREA,JCODE,IOBT)  =  3.70
          OEWIND ( 7,JAREA,JCODE,IOBT)  =  3.50
          OEWIND ( 8,JAREA,JCODE,IOBT)  =  3.50
          OEWIND ( 9,JAREA,JCODE,IOBT)  =  3.40
          OEWIND (10,JAREA,JCODE,IOBT)  =  3.30
          OEWIND (11,JAREA,JCODE,IOBT)  =  3.20
          OEWIND (12,JAREA,JCODE,IOBT)  =  3.20
          OEWIND (13,JAREA,JCODE,IOBT)  =  3.30
          OEWIND (14,JAREA,JCODE,IOBT)  =  3.60
          OEWIND (15,JAREA,JCODE,IOBT)  =  4.50
        ENDDO
      ENDDO
!*
!-----------------------------------------------------------------------

!        4.       OBS. RADIOSONDE HEIGHT ERRORS
!                 -----------------------------

      CALL CMOCTMAP('CODETOSQ',NOUT,NTEMP ,NLDTCD,IOBT,ICDT)

!*          4.1   AREA 1 (NORTH AMERICA)

      IAREA = 1

!*          4.1.1 ALL CODE TYPES

      DO JCODE = 1,NTEMCT
        OEHEIG ( 1,IAREA,JCODE,IOBT)  =  4.30*RG
        OEHEIG ( 2,IAREA,JCODE,IOBT)  =  4.40*RG
        OEHEIG ( 3,IAREA,JCODE,IOBT)  =  5.20*RG
        OEHEIG ( 4,IAREA,JCODE,IOBT)  =  8.40*RG
        OEHEIG ( 5,IAREA,JCODE,IOBT)  =  9.80*RG
        OEHEIG ( 6,IAREA,JCODE,IOBT)  = 10.70*RG
        OEHEIG ( 7,IAREA,JCODE,IOBT)  = 11.80*RG
        OEHEIG ( 8,IAREA,JCODE,IOBT)  = 13.20*RG
        OEHEIG ( 9,IAREA,JCODE,IOBT)  = 15.20*RG
        OEHEIG (10,IAREA,JCODE,IOBT)  = 18.10*RG
        OEHEIG (11,IAREA,JCODE,IOBT)  = 19.50*RG
        OEHEIG (12,IAREA,JCODE,IOBT)  = 22.50*RG
        OEHEIG (13,IAREA,JCODE,IOBT)  = 25.00*RG
        OEHEIG (14,IAREA,JCODE,IOBT)  = 32.00*RG
        OEHEIG (15,IAREA,JCODE,IOBT)  = 40.00*RG
      ENDDO

!*          4.2   AREA 2 (AFRICA, ARABIA AND SOUTH AMERICA)

      IAREA = 2

!*          4.2.1 ALL CODE TYPES

      DO JCODE = 1,NTEMCT
        OEHEIG ( 1,IAREA,JCODE,IOBT)  =  6.45*RG
        OEHEIG ( 2,IAREA,JCODE,IOBT)  =  6.60*RG
        OEHEIG ( 3,IAREA,JCODE,IOBT)  =  7.80*RG
        OEHEIG ( 4,IAREA,JCODE,IOBT)  = 12.60*RG
        OEHEIG ( 5,IAREA,JCODE,IOBT)  = 14.70*RG
        OEHEIG ( 6,IAREA,JCODE,IOBT)  = 16.05*RG
        OEHEIG ( 7,IAREA,JCODE,IOBT)  = 17.70*RG
        OEHEIG ( 8,IAREA,JCODE,IOBT)  = 19.80*RG
        OEHEIG ( 9,IAREA,JCODE,IOBT)  = 22.80*RG
        OEHEIG (10,IAREA,JCODE,IOBT)  = 27.15*RG
        OEHEIG (11,IAREA,JCODE,IOBT)  = 29.25*RG
        OEHEIG (12,IAREA,JCODE,IOBT)  = 33.75*RG
        OEHEIG (13,IAREA,JCODE,IOBT)  = 37.50*RG
        OEHEIG (14,IAREA,JCODE,IOBT)  = 48.00*RG
        OEHEIG (15,IAREA,JCODE,IOBT)  = 60.00*RG
      ENDDO

!*          4.3   AREA 3 (THE REST)

      IAREA = 3

!*          4.3.1 ALL CODE TYPES

      DO JCODE = 1,NTEMCT
        OEHEIG ( 1,IAREA,JCODE,IOBT)  =  8.60*RG
        OEHEIG ( 2,IAREA,JCODE,IOBT)  =  8.80*RG
        OEHEIG ( 3,IAREA,JCODE,IOBT)  = 10.40*RG
        OEHEIG ( 4,IAREA,JCODE,IOBT)  = 16.80*RG
        OEHEIG ( 5,IAREA,JCODE,IOBT)  = 19.60*RG
        OEHEIG ( 6,IAREA,JCODE,IOBT)  = 21.40*RG
        OEHEIG ( 7,IAREA,JCODE,IOBT)  = 23.60*RG
        OEHEIG ( 8,IAREA,JCODE,IOBT)  = 26.40*RG
        OEHEIG ( 9,IAREA,JCODE,IOBT)  = 30.40*RG
        OEHEIG (10,IAREA,JCODE,IOBT)  = 36.20*RG
        OEHEIG (11,IAREA,JCODE,IOBT)  = 39.00*RG
        OEHEIG (12,IAREA,JCODE,IOBT)  = 45.00*RG
        OEHEIG (13,IAREA,JCODE,IOBT)  = 50.00*RG
        OEHEIG (14,IAREA,JCODE,IOBT)  = 64.00*RG
        OEHEIG (15,IAREA,JCODE,IOBT)  = 80.00*RG
      ENDDO
!*
!-----------------------------------------------------------------------

!        5.       OBS. RADIOSONDE TEMPERATURE ERRORS
!                 ----------------------------------

      CALL CMOCTMAP('CODETOSQ',NOUT,NTEMP ,NLDTCD,IOBT,ICDT)

!*          5.1   ALL AREAS

      DO JAREA = 1,NMXEAREA

!*          5.1.1 ALL CODE TYPES

        DO JCODE = 1,NTEMCT
          OETEMP ( 1,JAREA,JCODE,IOBT)  =  1.70
          OETEMP ( 2,JAREA,JCODE,IOBT)  =  1.50
          OETEMP ( 3,JAREA,JCODE,IOBT)  =  1.30
          OETEMP ( 4,JAREA,JCODE,IOBT)  =  1.20
          OETEMP ( 5,JAREA,JCODE,IOBT)  =  1.20
          OETEMP ( 6,JAREA,JCODE,IOBT)  =  1.40
          OETEMP ( 7,JAREA,JCODE,IOBT)  =  1.50
          OETEMP ( 8,JAREA,JCODE,IOBT)  =  1.50
          OETEMP ( 9,JAREA,JCODE,IOBT)  =  1.60
          OETEMP (10,JAREA,JCODE,IOBT)  =  1.70
          OETEMP (11,JAREA,JCODE,IOBT)  =  1.80
          OETEMP (12,JAREA,JCODE,IOBT)  =  1.90
          OETEMP (13,JAREA,JCODE,IOBT)  =  2.00
          OETEMP (14,JAREA,JCODE,IOBT)  =  2.20
          OETEMP (15,JAREA,JCODE,IOBT)  =  2.50
        ENDDO
      ENDDO
!*
!-----------------------------------------------------------------------

!        6.       OBSERVATION SATOB WIND ERRORS
!                 -----------------------------

      CALL CMOCTMAP('CODETOSQ',NOUT,NSATOB,NSTBCD,IOBT,ICDT)

!*          6.1   ALL AREAS

      DO JAREA = 1,NMXEAREA

!*          6.1.1 ALL CODE TYPES

        DO JCODE = 1,NSABCT
          OEWIND ( 1,JAREA,JCODE,IOBT)  =  2.00
          OEWIND ( 2,JAREA,JCODE,IOBT)  =  2.00
          OEWIND ( 3,JAREA,JCODE,IOBT)  =  2.00
          OEWIND ( 4,JAREA,JCODE,IOBT)  =  3.50
          OEWIND ( 5,JAREA,JCODE,IOBT)  =  4.30
          OEWIND ( 6,JAREA,JCODE,IOBT)  =  5.00
          OEWIND ( 7,JAREA,JCODE,IOBT)  =  5.00
          OEWIND ( 8,JAREA,JCODE,IOBT)  =  5.00
          OEWIND ( 9,JAREA,JCODE,IOBT)  =  5.00
          OEWIND (10,JAREA,JCODE,IOBT)  =  5.00
          OEWIND (11,JAREA,JCODE,IOBT)  =  5.00
          OEWIND (12,JAREA,JCODE,IOBT)  =  5.00
          OEWIND (13,JAREA,JCODE,IOBT)  =  5.00
          OEWIND (14,JAREA,JCODE,IOBT)  =  5.00
          OEWIND (15,JAREA,JCODE,IOBT)  =  5.70
        ENDDO
      ENDDO
!*
!-----------------------------------------------------------------------

!        7.       OBSERVATION AIREP WIND ERRORS
!                 -----------------------------

      CALL CMOCTMAP('CODETOSQ',NOUT,NAIREP,NAIRCD,IOBT,ICDT)

!*          7.1   ALL AREAS

      DO JAREA = 1,NMXEAREA

!*          7.1.1 ALL CODE TYPES

        DO JCODE = 1,NAIRCT
          OEWIND ( 1,JAREA,JCODE,IOBT)  =  2.50
          OEWIND ( 2,JAREA,JCODE,IOBT)  =  2.50
          OEWIND ( 3,JAREA,JCODE,IOBT)  =  3.00
          OEWIND ( 4,JAREA,JCODE,IOBT)  =  3.50
          OEWIND ( 5,JAREA,JCODE,IOBT)  =  4.00
          OEWIND ( 6,JAREA,JCODE,IOBT)  =  4.00
          OEWIND ( 7,JAREA,JCODE,IOBT)  =  4.00
          OEWIND ( 8,JAREA,JCODE,IOBT)  =  4.00
          OEWIND ( 9,JAREA,JCODE,IOBT)  =  4.00
          OEWIND (10,JAREA,JCODE,IOBT)  =  4.00
          OEWIND (11,JAREA,JCODE,IOBT)  =  4.00
          OEWIND (12,JAREA,JCODE,IOBT)  =  4.00
          OEWIND (13,JAREA,JCODE,IOBT)  =  4.00
          OEWIND (14,JAREA,JCODE,IOBT)  =  4.00
          OEWIND (15,JAREA,JCODE,IOBT)  =  4.00
        ENDDO
      ENDDO
!*
!-----------------------------------------------------------------------

!        8.       OBSERVATION AIREP TEMPERATURE ERRORS
!                 ------------------------------------

      CALL CMOCTMAP('CODETOSQ',NOUT,NAIREP,NAIRCD,IOBT,ICDT)

!*          8.1   ALL AREAS

      DO JAREA = 1,NMXEAREA

!*          8.1.1 ALL CODE TYPES

        DO JCODE = 1,NAIRCT
          OETEMP ( 1,JAREA,JCODE,IOBT)  =  1.40
          OETEMP ( 2,JAREA,JCODE,IOBT)  =  1.30
          OETEMP ( 3,JAREA,JCODE,IOBT)  =  1.20
          OETEMP ( 4,JAREA,JCODE,IOBT)  =  1.20
          OETEMP ( 5,JAREA,JCODE,IOBT)  =  1.20
          OETEMP ( 6,JAREA,JCODE,IOBT)  =  1.30
          OETEMP ( 7,JAREA,JCODE,IOBT)  =  1.30
          OETEMP ( 8,JAREA,JCODE,IOBT)  =  1.40
          OETEMP ( 9,JAREA,JCODE,IOBT)  =  1.40
          OETEMP (10,JAREA,JCODE,IOBT)  =  1.40
          OETEMP (11,JAREA,JCODE,IOBT)  =  1.50
          OETEMP (12,JAREA,JCODE,IOBT)  =  1.60
          OETEMP (13,JAREA,JCODE,IOBT)  =  1.80
          OETEMP (14,JAREA,JCODE,IOBT)  =  2.00
          OETEMP (15,JAREA,JCODE,IOBT)  =  2.20
        ENDDO
      ENDDO
!*
!-----------------------------------------------------------------------

!        9.       OBSERVATION SYNOP WIND ERRORS
!                 -----------------------------

      CALL CMOCTMAP('CODETOSQ',NOUT,NSYNOP,NSRSCD,IOBT,ICDT)

!*          9.1   ALL AREAS

      DO JAREA = 1,NMXEAREA

!*          9.1.1 ALL CODE TYPES

        DO JCODE = 1,NSYNCT
          OEWIND ( 1,JAREA,JCODE,IOBT)  =  3.00
          OEWIND ( 2,JAREA,JCODE,IOBT)  =  3.00
          OEWIND ( 3,JAREA,JCODE,IOBT)  =  3.00
          OEWIND ( 4,JAREA,JCODE,IOBT)  =  3.40
          OEWIND ( 5,JAREA,JCODE,IOBT)  =  3.60
          OEWIND ( 6,JAREA,JCODE,IOBT)  =  3.80
          OEWIND ( 7,JAREA,JCODE,IOBT)  =  3.20
          OEWIND ( 8,JAREA,JCODE,IOBT)  =  3.20
          OEWIND ( 9,JAREA,JCODE,IOBT)  =  2.40
          OEWIND (10,JAREA,JCODE,IOBT)  =  2.20
          OEWIND (11,JAREA,JCODE,IOBT)  =  2.00
          OEWIND (12,JAREA,JCODE,IOBT)  =  2.00
          OEWIND (13,JAREA,JCODE,IOBT)  =  2.00
          OEWIND (14,JAREA,JCODE,IOBT)  =  2.50
          OEWIND (15,JAREA,JCODE,IOBT)  =  3.00
        ENDDO
      ENDDO
!*
!-----------------------------------------------------------------------

!        10.      OBS. SYNOP HEIGHT ERRORS
!                 ------------------------

      CALL CMOCTMAP('CODETOSQ',NOUT,NSYNOP,NSRSCD,IOBT,ICDT)

!*          10.1  ALL AREAS

      DO JAREA = 1,NMXEAREA

!*          10.1.1 LAND STATION (CODE TYPE 11)

        CALL CMOCTMAP('CODETOSQ',NOUT,NSYNOP,NSRSCD,IOBT,ICDT)
        OEHEIG ( 1,JAREA,ICDT,IOBT)  =  7.00*RG
        OEHEIG ( 2,JAREA,ICDT,IOBT)  =  8.00*RG
        OEHEIG ( 3,JAREA,ICDT,IOBT)  =  8.60*RG
        OEHEIG ( 4,JAREA,ICDT,IOBT)  = 12.10*RG
        OEHEIG ( 5,JAREA,ICDT,IOBT)  = 14.90*RG
        OEHEIG ( 6,JAREA,ICDT,IOBT)  = 18.80*RG
        OEHEIG ( 7,JAREA,ICDT,IOBT)  = 25.40*RG
        OEHEIG ( 8,JAREA,ICDT,IOBT)  = 27.70*RG
        OEHEIG ( 9,JAREA,ICDT,IOBT)  = 32.40*RG
        OEHEIG (10,JAREA,ICDT,IOBT)  = 39.40*RG
        OEHEIG (11,JAREA,ICDT,IOBT)  = 50.30*RG
        OEHEIG (12,JAREA,ICDT,IOBT)  = 59.30*RG
        OEHEIG (13,JAREA,ICDT,IOBT)  = 69.80*RG
        OEHEIG (14,JAREA,ICDT,IOBT)  = 96.00*RG
        OEHEIG (15,JAREA,ICDT,IOBT)  =114.20*RG

!*          10.1.2 LAND STATION (CODE TYPE 14)

        CALL CMOCTMAP('CODETOSQ',NOUT,NSYNOP,NATSCD,IOBT,ICDT)
        OEHEIG ( 1,JAREA,ICDT,IOBT)  =  7.00*RG
        OEHEIG ( 2,JAREA,ICDT,IOBT)  =  8.00*RG
        OEHEIG ( 3,JAREA,ICDT,IOBT)  =  8.60*RG
        OEHEIG ( 4,JAREA,ICDT,IOBT)  = 12.10*RG
        OEHEIG ( 5,JAREA,ICDT,IOBT)  = 14.90*RG
        OEHEIG ( 6,JAREA,ICDT,IOBT)  = 18.80*RG
        OEHEIG ( 7,JAREA,ICDT,IOBT)  = 25.40*RG
        OEHEIG ( 8,JAREA,ICDT,IOBT)  = 27.70*RG
        OEHEIG ( 9,JAREA,ICDT,IOBT)  = 32.40*RG
        OEHEIG (10,JAREA,ICDT,IOBT)  = 39.40*RG
        OEHEIG (11,JAREA,ICDT,IOBT)  = 50.30*RG
        OEHEIG (12,JAREA,ICDT,IOBT)  = 59.30*RG
        OEHEIG (13,JAREA,ICDT,IOBT)  = 69.80*RG
        OEHEIG (14,JAREA,ICDT,IOBT)  = 96.00*RG
        OEHEIG (15,JAREA,ICDT,IOBT)  =114.20*RG

!*          10.1.3 SHIP STATION (CODE TYPE 21)

        CALL CMOCTMAP('CODETOSQ',NOUT,NSYNOP,NSHSCD,IOBT,ICDT)
        OEHEIG ( 1,JAREA,ICDT,IOBT)  = 14.00*RG
        OEHEIG ( 2,JAREA,ICDT,IOBT)  = 14.00*RG
        OEHEIG ( 3,JAREA,ICDT,IOBT)  = 14.00*RG
        OEHEIG ( 4,JAREA,ICDT,IOBT)  = 14.00*RG
        OEHEIG ( 5,JAREA,ICDT,IOBT)  = 14.00*RG
        OEHEIG ( 6,JAREA,ICDT,IOBT)  = 14.00*RG
        OEHEIG ( 7,JAREA,ICDT,IOBT)  = 14.00*RG
        OEHEIG ( 8,JAREA,ICDT,IOBT)  = 14.00*RG
        OEHEIG ( 9,JAREA,ICDT,IOBT)  = 14.00*RG
        OEHEIG (10,JAREA,ICDT,IOBT)  = 14.00*RG
        OEHEIG (11,JAREA,ICDT,IOBT)  = 14.00*RG
        OEHEIG (12,JAREA,ICDT,IOBT)  = 14.00*RG
        OEHEIG (13,JAREA,ICDT,IOBT)  = 14.00*RG
        OEHEIG (14,JAREA,ICDT,IOBT)  = 14.00*RG
        OEHEIG (15,JAREA,ICDT,IOBT)  = 14.00*RG

!*          10.1.4 SHIP STATION (CODE TYPE 22)

        CALL CMOCTMAP('CODETOSQ',NOUT,NSYNOP,NABSCD,IOBT,ICDT)
        OEHEIG ( 1,JAREA,ICDT,IOBT)  = 14.00*RG
        OEHEIG ( 2,JAREA,ICDT,IOBT)  = 14.00*RG
        OEHEIG ( 3,JAREA,ICDT,IOBT)  = 14.00*RG
        OEHEIG ( 4,JAREA,ICDT,IOBT)  = 14.00*RG
        OEHEIG ( 5,JAREA,ICDT,IOBT)  = 14.00*RG
        OEHEIG ( 6,JAREA,ICDT,IOBT)  = 14.00*RG
        OEHEIG ( 7,JAREA,ICDT,IOBT)  = 14.00*RG
        OEHEIG ( 8,JAREA,ICDT,IOBT)  = 14.00*RG
        OEHEIG ( 9,JAREA,ICDT,IOBT)  = 14.00*RG
        OEHEIG (10,JAREA,ICDT,IOBT)  = 14.00*RG
        OEHEIG (11,JAREA,ICDT,IOBT)  = 14.00*RG
        OEHEIG (12,JAREA,ICDT,IOBT)  = 14.00*RG
        OEHEIG (13,JAREA,ICDT,IOBT)  = 14.00*RG
        OEHEIG (14,JAREA,ICDT,IOBT)  = 14.00*RG
        OEHEIG (15,JAREA,ICDT,IOBT)  = 14.00*RG

!*          10.1.5 SHIP STATION (CODE TYPE 23)

        CALL CMOCTMAP('CODETOSQ',NOUT,NSYNOP,NSHRED,IOBT,ICDT)
        OEHEIG ( 1,JAREA,ICDT,IOBT)  = 14.00*RG
        OEHEIG ( 2,JAREA,ICDT,IOBT)  = 14.00*RG
        OEHEIG ( 3,JAREA,ICDT,IOBT)  = 14.00*RG
        OEHEIG ( 4,JAREA,ICDT,IOBT)  = 14.00*RG
        OEHEIG ( 5,JAREA,ICDT,IOBT)  = 14.00*RG
        OEHEIG ( 6,JAREA,ICDT,IOBT)  = 14.00*RG
        OEHEIG ( 7,JAREA,ICDT,IOBT)  = 14.00*RG
        OEHEIG ( 8,JAREA,ICDT,IOBT)  = 14.00*RG
        OEHEIG ( 9,JAREA,ICDT,IOBT)  = 14.00*RG
        OEHEIG (10,JAREA,ICDT,IOBT)  = 14.00*RG
        OEHEIG (11,JAREA,ICDT,IOBT)  = 14.00*RG
        OEHEIG (12,JAREA,ICDT,IOBT)  = 14.00*RG
        OEHEIG (13,JAREA,ICDT,IOBT)  = 14.00*RG
        OEHEIG (14,JAREA,ICDT,IOBT)  = 14.00*RG
        OEHEIG (15,JAREA,ICDT,IOBT)  = 14.00*RG

!*          10.1.6 SHIP STATION (CODE TYPE 24)

        CALL CMOCTMAP('CODETOSQ',NOUT,NSYNOP,NATSHS,IOBT,ICDT)
        OEHEIG ( 1,JAREA,ICDT,IOBT)  = 14.00*RG
        OEHEIG ( 2,JAREA,ICDT,IOBT)  = 14.00*RG
        OEHEIG ( 3,JAREA,ICDT,IOBT)  = 14.00*RG
        OEHEIG ( 4,JAREA,ICDT,IOBT)  = 14.00*RG
        OEHEIG ( 5,JAREA,ICDT,IOBT)  = 14.00*RG
        OEHEIG ( 6,JAREA,ICDT,IOBT)  = 14.00*RG
        OEHEIG ( 7,JAREA,ICDT,IOBT)  = 14.00*RG
        OEHEIG ( 8,JAREA,ICDT,IOBT)  = 14.00*RG
        OEHEIG ( 9,JAREA,ICDT,IOBT)  = 14.00*RG
        OEHEIG (10,JAREA,ICDT,IOBT)  = 14.00*RG
        OEHEIG (11,JAREA,ICDT,IOBT)  = 14.00*RG
        OEHEIG (12,JAREA,ICDT,IOBT)  = 14.00*RG
        OEHEIG (13,JAREA,ICDT,IOBT)  = 14.00*RG
        OEHEIG (14,JAREA,ICDT,IOBT)  = 14.00*RG
        OEHEIG (15,JAREA,ICDT,IOBT)  = 14.00*RG
      ENDDO
!*
!-----------------------------------------------------------------------

!        11.      OBS. SYNOP TEMPERATURE ERRORS
!                 -----------------------------

      CALL CMOCTMAP('CODETOSQ',NOUT,NSYNOP,NSRSCD,IOBT,ICDT)

!*          11.1  ALL AREAS

      DO JAREA = 1,NMXEAREA

!*          11.1.1 LAND STATION (CODE TYPE 11)

        CALL CMOCTMAP('CODETOSQ',NOUT,NSYNOP,NSRSCD,IOBT,ICDT)
        OETEMP ( 1,JAREA,ICDT,IOBT)  =  2.00
        OETEMP ( 2,JAREA,ICDT,IOBT)  =  1.50
        OETEMP ( 3,JAREA,ICDT,IOBT)  =  1.30
        OETEMP ( 4,JAREA,ICDT,IOBT)  =  1.20
        OETEMP ( 5,JAREA,ICDT,IOBT)  =  1.30
        OETEMP ( 6,JAREA,ICDT,IOBT)  =  1.50
        OETEMP ( 7,JAREA,ICDT,IOBT)  =  1.80
        OETEMP ( 8,JAREA,ICDT,IOBT)  =  1.80
        OETEMP ( 9,JAREA,ICDT,IOBT)  =  1.90
        OETEMP (10,JAREA,ICDT,IOBT)  =  2.00
        OETEMP (11,JAREA,ICDT,IOBT)  =  2.20
        OETEMP (12,JAREA,ICDT,IOBT)  =  2.40
        OETEMP (13,JAREA,ICDT,IOBT)  =  2.50
        OETEMP (14,JAREA,ICDT,IOBT)  =  2.50
        OETEMP (15,JAREA,ICDT,IOBT)  =  2.50

!*          11.1.2 LAND STATION (CODE TYPE 14)

        CALL CMOCTMAP('CODETOSQ',NOUT,NSYNOP,NATSCD,IOBT,ICDT)
        OETEMP ( 1,JAREA,ICDT,IOBT)  =  2.00
        OETEMP ( 2,JAREA,ICDT,IOBT)  =  1.50
        OETEMP ( 3,JAREA,ICDT,IOBT)  =  1.30
        OETEMP ( 4,JAREA,ICDT,IOBT)  =  1.20
        OETEMP ( 5,JAREA,ICDT,IOBT)  =  1.30
        OETEMP ( 6,JAREA,ICDT,IOBT)  =  1.50
        OETEMP ( 7,JAREA,ICDT,IOBT)  =  1.80
        OETEMP ( 8,JAREA,ICDT,IOBT)  =  1.80
        OETEMP ( 9,JAREA,ICDT,IOBT)  =  1.90
        OETEMP (10,JAREA,ICDT,IOBT)  =  2.00
        OETEMP (11,JAREA,ICDT,IOBT)  =  2.20
        OETEMP (12,JAREA,ICDT,IOBT)  =  2.40
        OETEMP (13,JAREA,ICDT,IOBT)  =  2.50
        OETEMP (14,JAREA,ICDT,IOBT)  =  2.50
        OETEMP (15,JAREA,ICDT,IOBT)  =  2.50

!*          11.1.3 SHIP STATION (CODE TYPE 21)

        CALL CMOCTMAP('CODETOSQ',NOUT,NSYNOP,NSHSCD,IOBT,ICDT)
        OETEMP ( 1,JAREA,ICDT,IOBT)  =  1.80
        OETEMP ( 2,JAREA,ICDT,IOBT)  =  1.80
        OETEMP ( 3,JAREA,ICDT,IOBT)  =  1.80
        OETEMP ( 4,JAREA,ICDT,IOBT)  =  1.80
        OETEMP ( 5,JAREA,ICDT,IOBT)  =  1.80
        OETEMP ( 6,JAREA,ICDT,IOBT)  =  1.80
        OETEMP ( 7,JAREA,ICDT,IOBT)  =  1.80
        OETEMP ( 8,JAREA,ICDT,IOBT)  =  1.80
        OETEMP ( 9,JAREA,ICDT,IOBT)  =  1.80
        OETEMP (10,JAREA,ICDT,IOBT)  =  1.80
        OETEMP (11,JAREA,ICDT,IOBT)  =  1.80
        OETEMP (12,JAREA,ICDT,IOBT)  =  1.80
        OETEMP (13,JAREA,ICDT,IOBT)  =  1.80
        OETEMP (14,JAREA,ICDT,IOBT)  =  1.80
        OETEMP (15,JAREA,ICDT,IOBT)  =  1.80

!*          11.1.4 SHIP STATION (CODE TYPE 22)

        CALL CMOCTMAP('CODETOSQ',NOUT,NSYNOP,NABSCD,IOBT,ICDT)
        OETEMP ( 2,JAREA,ICDT,IOBT)  =  1.80
        OETEMP ( 3,JAREA,ICDT,IOBT)  =  1.80
        OETEMP ( 4,JAREA,ICDT,IOBT)  =  1.80
        OETEMP ( 5,JAREA,ICDT,IOBT)  =  1.80
        OETEMP ( 6,JAREA,ICDT,IOBT)  =  1.80
        OETEMP ( 7,JAREA,ICDT,IOBT)  =  1.80
        OETEMP ( 8,JAREA,ICDT,IOBT)  =  1.80
        OETEMP ( 9,JAREA,ICDT,IOBT)  =  1.80
        OETEMP (10,JAREA,ICDT,IOBT)  =  1.80
        OETEMP (11,JAREA,ICDT,IOBT)  =  1.80
        OETEMP (12,JAREA,ICDT,IOBT)  =  1.80
        OETEMP (13,JAREA,ICDT,IOBT)  =  1.80
        OETEMP (14,JAREA,ICDT,IOBT)  =  1.80
        OETEMP (15,JAREA,ICDT,IOBT)  =  1.80

!*          11.1.5 SHIP STATION (CODE TYPE 23)

        CALL CMOCTMAP('CODETOSQ',NOUT,NSYNOP,NSHRED,IOBT,ICDT)
        OETEMP ( 1,JAREA,ICDT,IOBT)  =  1.80
        OETEMP ( 2,JAREA,ICDT,IOBT)  =  1.80
        OETEMP ( 3,JAREA,ICDT,IOBT)  =  1.80
        OETEMP ( 4,JAREA,ICDT,IOBT)  =  1.80
        OETEMP ( 5,JAREA,ICDT,IOBT)  =  1.80
        OETEMP ( 6,JAREA,ICDT,IOBT)  =  1.80
        OETEMP ( 7,JAREA,ICDT,IOBT)  =  1.80
        OETEMP ( 8,JAREA,ICDT,IOBT)  =  1.80
        OETEMP ( 9,JAREA,ICDT,IOBT)  =  1.80
        OETEMP (10,JAREA,ICDT,IOBT)  =  1.80
        OETEMP (11,JAREA,ICDT,IOBT)  =  1.80
        OETEMP (12,JAREA,ICDT,IOBT)  =  1.80
        OETEMP (13,JAREA,ICDT,IOBT)  =  1.80
        OETEMP (14,JAREA,ICDT,IOBT)  =  1.80
        OETEMP (15,JAREA,ICDT,IOBT)  =  1.80

!*          11.1.6 SHIP STATION (CODE TYPE 24)

        CALL CMOCTMAP('CODETOSQ',NOUT,NSYNOP,NATSHS,IOBT,ICDT)
        OETEMP ( 1,JAREA,ICDT,IOBT)  =  1.80
        OETEMP ( 2,JAREA,ICDT,IOBT)  =  1.80
        OETEMP ( 3,JAREA,ICDT,IOBT)  =  1.80
        OETEMP ( 4,JAREA,ICDT,IOBT)  =  1.80
        OETEMP ( 5,JAREA,ICDT,IOBT)  =  1.80
        OETEMP ( 6,JAREA,ICDT,IOBT)  =  1.80
        OETEMP ( 7,JAREA,ICDT,IOBT)  =  1.80
        OETEMP ( 8,JAREA,ICDT,IOBT)  =  1.80
        OETEMP ( 9,JAREA,ICDT,IOBT)  =  1.80
        OETEMP (10,JAREA,ICDT,IOBT)  =  1.80
        OETEMP (11,JAREA,ICDT,IOBT)  =  1.80
        OETEMP (12,JAREA,ICDT,IOBT)  =  1.80
        OETEMP (13,JAREA,ICDT,IOBT)  =  1.80
        OETEMP (14,JAREA,ICDT,IOBT)  =  1.80
        OETEMP (15,JAREA,ICDT,IOBT)  =  1.80
      ENDDO
!*
!-----------------------------------------------------------------------

!        12.      OBS. DRIBU WIND ERRORS
!                 ----------------------

      CALL CMOCTMAP('CODETOSQ',NOUT,NDRIBU,NDRBCD,IOBT,ICDT)

!*          12.1  ALL AREAS

      DO JAREA = 1,NMXEAREA

!*          12.1.1 ALL CODE TYPES

        DO JCODE = 1,NDRICT
          OEWIND ( 1,JAREA,JCODE,IOBT)  =  2.40
          OEWIND ( 2,JAREA,JCODE,IOBT)  =  2.40
          OEWIND ( 3,JAREA,JCODE,IOBT)  =  2.50
          OEWIND ( 4,JAREA,JCODE,IOBT)  =  3.40
          OEWIND ( 5,JAREA,JCODE,IOBT)  =  3.60
          OEWIND ( 6,JAREA,JCODE,IOBT)  =  3.80
          OEWIND ( 7,JAREA,JCODE,IOBT)  =  3.20
          OEWIND ( 8,JAREA,JCODE,IOBT)  =  3.20
          OEWIND ( 9,JAREA,JCODE,IOBT)  =  2.40
          OEWIND (10,JAREA,JCODE,IOBT)  =  2.20
          OEWIND (11,JAREA,JCODE,IOBT)  =  2.00
          OEWIND (12,JAREA,JCODE,IOBT)  =  2.00
          OEWIND (13,JAREA,JCODE,IOBT)  =  2.00
          OEWIND (14,JAREA,JCODE,IOBT)  =  2.50
          OEWIND (15,JAREA,JCODE,IOBT)  =  3.00
        ENDDO
      ENDDO
!*
!-----------------------------------------------------------------------

!        13.      OBS. DRIBU HEIGHT ERRORS
!                 ------------------------

      CALL CMOCTMAP('CODETOSQ',NOUT,NDRIBU,NDRBCD,IOBT,ICDT)

!*          13.1  ALL AREAS

      DO JAREA = 1,NMXEAREA

!*          13.1.1 ALL CODE TYPES

        DO JCODE = 1,NDRICT
          OEHEIG ( 1,JAREA,JCODE,IOBT)  = 11.50*RG
          OEHEIG ( 2,JAREA,JCODE,IOBT)  = 11.50*RG
          OEHEIG ( 3,JAREA,JCODE,IOBT)  = 17.20*RG
          OEHEIG ( 4,JAREA,JCODE,IOBT)  = 24.20*RG
          OEHEIG ( 5,JAREA,JCODE,IOBT)  = 29.80*RG
          OEHEIG ( 6,JAREA,JCODE,IOBT)  = 37.60*RG
          OEHEIG ( 7,JAREA,JCODE,IOBT)  = 50.80*RG
          OEHEIG ( 8,JAREA,JCODE,IOBT)  = 55.40*RG
          OEHEIG ( 9,JAREA,JCODE,IOBT)  = 64.80*RG
          OEHEIG (10,JAREA,JCODE,IOBT)  = 78.80*RG
          OEHEIG (11,JAREA,JCODE,IOBT)  =100.60*RG
          OEHEIG (12,JAREA,JCODE,IOBT)  =118.60*RG
          OEHEIG (13,JAREA,JCODE,IOBT)  =139.60*RG
          OEHEIG (14,JAREA,JCODE,IOBT)  =192.00*RG
          OEHEIG (15,JAREA,JCODE,IOBT)  =228.40*RG
        ENDDO
      ENDDO
!*
!-----------------------------------------------------------------------

!        14.      OBS. DRIBU TEMPERATURE ERRORS
!                 -----------------------------

      CALL CMOCTMAP('CODETOSQ',NOUT,NDRIBU,NDRBCD,IOBT,ICDT)

!*          14.1  ALL AREAS

      DO JAREA = 1,NMXEAREA

!*          14.1.1 ALL CODE TYPES

        DO JCODE = 1,NDRICT
          OETEMP ( 1,JAREA,JCODE,IOBT)  =  1.80
          OETEMP ( 2,JAREA,JCODE,IOBT)  =  1.50
          OETEMP ( 3,JAREA,JCODE,IOBT)  =  1.30
          OETEMP ( 4,JAREA,JCODE,IOBT)  =  1.20
          OETEMP ( 5,JAREA,JCODE,IOBT)  =  1.30
          OETEMP ( 6,JAREA,JCODE,IOBT)  =  1.50
          OETEMP ( 7,JAREA,JCODE,IOBT)  =  1.80
          OETEMP ( 8,JAREA,JCODE,IOBT)  =  1.80
          OETEMP ( 9,JAREA,JCODE,IOBT)  =  1.90
          OETEMP (10,JAREA,JCODE,IOBT)  =  2.00
          OETEMP (11,JAREA,JCODE,IOBT)  =  2.20
          OETEMP (12,JAREA,JCODE,IOBT)  =  2.40
          OETEMP (13,JAREA,JCODE,IOBT)  =  2.50
          OETEMP (14,JAREA,JCODE,IOBT)  =  2.50
          OETEMP (15,JAREA,JCODE,IOBT)  =  2.50
        ENDDO
      ENDDO
!*
!-----------------------------------------------------------------------

!        15.      OBS. PAOB HEIGHT ERRORS
!                 -----------------------

      CALL CMOCTMAP('CODETOSQ',NOUT,NPAOB ,NPABCD,IOBT,ICDT)

!*          15.1  ALL AREAS

      DO JAREA = 1,NMXEAREA

!*          15.1.1 ALL CODE TYPES

        DO JCODE = 1,NPAOCT
          OEHEIG ( 1,JAREA,JCODE,IOBT)  = 24.00*RG
          OEHEIG ( 2,JAREA,JCODE,IOBT)  = 24.00*RG
          OEHEIG ( 3,JAREA,JCODE,IOBT)  = 24.00*RG
          OEHEIG ( 4,JAREA,JCODE,IOBT)  = 24.00*RG
          OEHEIG ( 5,JAREA,JCODE,IOBT)  = 24.00*RG
          OEHEIG ( 6,JAREA,JCODE,IOBT)  = 24.00*RG
          OEHEIG ( 7,JAREA,JCODE,IOBT)  = 24.00*RG
          OEHEIG ( 8,JAREA,JCODE,IOBT)  = 24.00*RG
          OEHEIG ( 9,JAREA,JCODE,IOBT)  = 24.00*RG
          OEHEIG (10,JAREA,JCODE,IOBT)  = 24.00*RG
          OEHEIG (11,JAREA,JCODE,IOBT)  = 24.00*RG
          OEHEIG (12,JAREA,JCODE,IOBT)  = 24.00*RG
          OEHEIG (13,JAREA,JCODE,IOBT)  = 24.00*RG
          OEHEIG (14,JAREA,JCODE,IOBT)  = 24.00*RG
          OEHEIG (15,JAREA,JCODE,IOBT)  = 24.00*RG
        ENDDO
      ENDDO
!*
!-----------------------------------------------------------------------

!        16.      OBSERVATION PILOT WIND ERRORS
!                 -----------------------------

      CALL CMOCTMAP('CODETOSQ',NOUT,NPILOT,NLDPCD,IOBT,ICDT)

!*          16.1  ALL AREAS

      DO JAREA = 1,NMXEAREA

!*          16.1.1 ALL CODE TYPES

        DO JCODE = 1,NPILCT
          OEWIND ( 1,JAREA,JCODE,IOBT)  =  2.30
          OEWIND ( 2,JAREA,JCODE,IOBT)  =  2.30
          OEWIND ( 3,JAREA,JCODE,IOBT)  =  2.50
          OEWIND ( 4,JAREA,JCODE,IOBT)  =  3.00
          OEWIND ( 5,JAREA,JCODE,IOBT)  =  3.50
          OEWIND ( 6,JAREA,JCODE,IOBT)  =  3.70
          OEWIND ( 7,JAREA,JCODE,IOBT)  =  3.50
          OEWIND ( 8,JAREA,JCODE,IOBT)  =  3.50
          OEWIND ( 9,JAREA,JCODE,IOBT)  =  3.40
          OEWIND (10,JAREA,JCODE,IOBT)  =  3.30
          OEWIND (11,JAREA,JCODE,IOBT)  =  3.20
          OEWIND (12,JAREA,JCODE,IOBT)  =  3.20
          OEWIND (13,JAREA,JCODE,IOBT)  =  3.30
          OEWIND (14,JAREA,JCODE,IOBT)  =  3.60
          OEWIND (15,JAREA,JCODE,IOBT)  =  4.50
        ENDDO
      ENDDO
!*
!-----------------------------------------------------------------------

!        17.      PILOT HEIGHT ERRORS
!                 -------------------

      CALL CMOCTMAP('CODETOSQ',NOUT,NPILOT,NLDPCD,IOBT,ICDT)

!*          17.1  AREA 1 (NORTH AMERICA)

      IAREA = 1

!*          17.1.1 ALL CODE TYPES

      DO JCODE = 1,NPILCT
        OEHEIG ( 1,IAREA,JCODE,IOBT)  =  4.30*RG
        OEHEIG ( 2,IAREA,JCODE,IOBT)  =  4.40*RG
        OEHEIG ( 3,IAREA,JCODE,IOBT)  =  5.20*RG
        OEHEIG ( 4,IAREA,JCODE,IOBT)  =  8.40*RG
        OEHEIG ( 5,IAREA,JCODE,IOBT)  =  9.80*RG
        OEHEIG ( 6,IAREA,JCODE,IOBT)  = 10.70*RG
        OEHEIG ( 7,IAREA,JCODE,IOBT)  = 11.80*RG
        OEHEIG ( 8,IAREA,JCODE,IOBT)  = 13.20*RG
        OEHEIG ( 9,IAREA,JCODE,IOBT)  = 15.20*RG
        OEHEIG (10,IAREA,JCODE,IOBT)  = 18.10*RG
        OEHEIG (11,IAREA,JCODE,IOBT)  = 19.50*RG
        OEHEIG (12,IAREA,JCODE,IOBT)  = 22.50*RG
        OEHEIG (13,IAREA,JCODE,IOBT)  = 25.00*RG
        OEHEIG (14,IAREA,JCODE,IOBT)  = 32.00*RG
        OEHEIG (15,IAREA,JCODE,IOBT)  = 40.00*RG
      ENDDO

!*          17.2  AREA 2 (AFRICA, ARABIA AND SOUTH AMERICA)

      IAREA = 2

!*          17.2.1 ALL CODE TYPES

      DO JCODE = 1,NPILCT
        OEHEIG ( 1,IAREA,JCODE,IOBT)  =  8.60*RG
        OEHEIG ( 2,IAREA,JCODE,IOBT)  =  8.80*RG
        OEHEIG ( 3,IAREA,JCODE,IOBT)  = 10.40*RG
        OEHEIG ( 4,IAREA,JCODE,IOBT)  = 16.80*RG
        OEHEIG ( 5,IAREA,JCODE,IOBT)  = 19.60*RG
        OEHEIG ( 6,IAREA,JCODE,IOBT)  = 21.40*RG
        OEHEIG ( 7,IAREA,JCODE,IOBT)  = 23.60*RG
        OEHEIG ( 8,IAREA,JCODE,IOBT)  = 26.40*RG
        OEHEIG ( 9,IAREA,JCODE,IOBT)  = 30.40*RG
        OEHEIG (10,IAREA,JCODE,IOBT)  = 36.20*RG
        OEHEIG (11,IAREA,JCODE,IOBT)  = 39.00*RG
        OEHEIG (12,IAREA,JCODE,IOBT)  = 45.00*RG
        OEHEIG (13,IAREA,JCODE,IOBT)  = 50.00*RG
        OEHEIG (14,IAREA,JCODE,IOBT)  = 64.00*RG
        OEHEIG (15,IAREA,JCODE,IOBT)  = 80.00*RG
      ENDDO

!*          17.3  AREA 3 (THE REST)

      IAREA = 3

!*          17.3.1 ALL CODE TYPES

      DO JCODE = 1,NPILCT
        OEHEIG ( 1,IAREA,JCODE,IOBT)  =  6.45*RG
        OEHEIG ( 2,IAREA,JCODE,IOBT)  =  6.60*RG
        OEHEIG ( 3,IAREA,JCODE,IOBT)  =  7.80*RG
        OEHEIG ( 4,IAREA,JCODE,IOBT)  = 12.60*RG
        OEHEIG ( 5,IAREA,JCODE,IOBT)  = 14.70*RG
        OEHEIG ( 6,IAREA,JCODE,IOBT)  = 16.05*RG
        OEHEIG ( 7,IAREA,JCODE,IOBT)  = 17.70*RG
        OEHEIG ( 8,IAREA,JCODE,IOBT)  = 19.80*RG
        OEHEIG ( 9,IAREA,JCODE,IOBT)  = 22.80*RG
        OEHEIG (10,IAREA,JCODE,IOBT)  = 27.15*RG
        OEHEIG (11,IAREA,JCODE,IOBT)  = 29.25*RG
        OEHEIG (12,IAREA,JCODE,IOBT)  = 33.75*RG
        OEHEIG (13,IAREA,JCODE,IOBT)  = 37.50*RG
        OEHEIG (14,IAREA,JCODE,IOBT)  = 48.00*RG
        OEHEIG (15,IAREA,JCODE,IOBT)  = 60.00*RG
      ENDDO
!*
!-----------------------------------------------------------------------

!        18.      SATEM/TOVS THICKNESS ERRORS
!                 ---------------------------

      CALL CMOCTMAP('CODETOSQ',NOUT,NSATEM,NSTMCD,IOBT,ICDT)

!*          18.1   ALL AREAS

      DO JAREA = 1,NMXEAREA

!*          18.2   ALL CODE TYPES

        DO JCODE = 1,NSAMCT

!*          18.3   CLEAR ERRORS

          OECLETH( 1,JAREA,JCODE,IOBT)  = 27.0*RG
          OECLETH( 2,JAREA,JCODE,IOBT)  = 17.0*RG
          OECLETH( 3,JAREA,JCODE,IOBT)  = 25.0*RG
          OECLETH( 4,JAREA,JCODE,IOBT)  = 53.0*RG
          OECLETH( 5,JAREA,JCODE,IOBT)  = 33.0*RG
          OECLETH( 6,JAREA,JCODE,IOBT)  = 36.0*RG
          OECLETH( 7,JAREA,JCODE,IOBT)  = 74.0*RG

!*          18.4   CLOUDY ERRORS

          OECLOTH( 1,JAREA,JCODE,IOBT)  = 33.0*RG
          OECLOTH( 2,JAREA,JCODE,IOBT)  = 20.0*RG
          OECLOTH( 3,JAREA,JCODE,IOBT)  = 31.0*RG
          OECLOTH( 4,JAREA,JCODE,IOBT)  = 56.0*RG
          OECLOTH( 5,JAREA,JCODE,IOBT)  = 33.0*RG
          OECLOTH( 6,JAREA,JCODE,IOBT)  = 36.0*RG
          OECLOTH( 7,JAREA,JCODE,IOBT)  = 74.0*RG

!*          18.5   MICROWAVE ERRORS

          OEMICTH( 1,JAREA,JCODE,IOBT)  = 33.0*RG
          OEMICTH( 2,JAREA,JCODE,IOBT)  = 20.0*RG
          OEMICTH( 3,JAREA,JCODE,IOBT)  = 31.0*RG
          OEMICTH( 4,JAREA,JCODE,IOBT)  = 56.0*RG
          OEMICTH( 5,JAREA,JCODE,IOBT)  = 33.0*RG
          OEMICTH( 6,JAREA,JCODE,IOBT)  = 36.0*RG
          OEMICTH( 7,JAREA,JCODE,IOBT)  = 74.0*RG
        ENDDO
      ENDDO
!*
!-----------------------------------------------------------------------

!        19.      RETURN
!                 ------

      RETURN
      END SUBROUTINE SUOBSERR
