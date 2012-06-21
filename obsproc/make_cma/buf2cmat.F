      SUBROUTINE BUF2CMAT(KBTYP,KBSUBT,KOBTYP,KCDTYP)

!**** SUBROUTINE BUF2CMAT - CONVERT BUFR TYPE AND SUBTYPE TO CMA
!                           OBS. AND CODE TYPE

!        D. VASILJEVIC   ECMWF     21/9/94

!     PURPOSE
!     -------

!        CONVERT BUFR TYPE AND SUBTYPE TO CMA OBS. AND CODE TYPE

!**   INTERFACE
!     ---------

!        CALL BUF2CMAT(KBTYP,KBSUBT,KOBTYP,KCDTYP)

!     WHERE:
!           KBTYP  = INPUT BUFR TYPE
!           KBSUBT = INPUT BUFR SUBTYPE
!           KOBTYP = CMA OBS. TYPE
!           KCDTYP = CMA CODE TYPE

!        BUF2CMAT IS CALLED BY SUBROUTINES:

!     METHOD
!     ------

!        KBTYP AND KBSUBT ARE TAKEN FROM NSEC1(6) AND NSEC1(7) (NOT
!     NKEY). ALL KNOWN COMBINATIONS ARE MAPPED ONTO THE CORRESPONDING
!     VALUES OF CMA.
!        IF THE INPUT BUFR TYPE AND SUBTYPE ARE NOT KNOWN, THE PROGRAM
!     TERMINATES WITH AN ERROR MESSAGE.

!     EXTERNALS
!     ---------

!        ENDRUN - ERROR EXIT ROUTINE

!-----------------------------------------------------------------------


      USE YOMCOCTP , ONLY : NSYNOP   ,NSRSCD   ,NATSCD   ,NSHSCD   ,
     &            NSHRED   ,NATSHS   ,NAIREP   ,NAIRCD   ,NCOLBA   ,
     &            NAMDAR   ,NACARS   ,NSATOB   ,NSTBCD   ,NSTB86   ,
     &            NSTB87   ,NROCOB   ,NROCSH   ,
     &            NDRIBU   ,NDRBCD   ,NBATHY   ,NTESAC   ,NTEMP    ,
     &            NLDTCD   ,NSHTCD   ,NTDROP   ,NMBTMP   ,NPILOT   ,
     &            NLDPCD   ,NSHPCD   ,NWPPCD   ,NSATEM   ,NSTMCD   ,
     &            NSTOVS   ,NGTHRB   ,NGTHR1   ,NGTHR2   ,NSSMI    ,
     &            NPAOB    ,NPABCD   ,NSCATT   ,NSCAT1   ,NSCAT2
      USE YOMBOCTP , ONLY : NBOTLSUR ,NBLSSTSY ,NBLSSTH1 ,NBLSSTSA ,
     &            NBLSSTH2 ,NBLSSTAS ,NBLSSTH3 ,NBOTSSUR ,NBSSSTD1 ,
     &            NBSSSTAS ,NBSSSTRS ,NBSSSTS1 ,NBSSSTS2 ,NBSSSTD2 ,
     &            NBSSSTD3 ,NBOTUPAS ,NBUSSTPI ,NBUSSTPS ,NBUSSTWP ,
     &            NBUSSTTS ,NBUSSTTD ,NBUSSTTM ,NBUSSTTE ,NBOTSATS ,
     &            NBSSTHT1 ,NBSSTHT2 ,NBSSTHT3 ,NBSSTHT4 ,NBSSTPAO ,
     &            NBSSTSLT ,NBSSTSPW ,NBSSTSHT ,NBSSTSME ,NBSSTTLT ,
     &            NBSSTTPW ,NBSSTTHT ,NBSSTTME ,NBOTAIRE ,NBAISTAI ,
     &            NBAISTCO ,NBAISTAM ,NBAISTAC ,NBOTSATO ,NBSOSTTW ,
     &            NBSOSTWO ,NBSOSTT1 ,NBSOSTT2 ,NBSOST86 ,NBSOST87 ,
     &            NBOTERS1 ,NBSSTHT5 ,NBUSSTTR ,NBUSSTRS ,
     &            NBERST01 ,NBERST02 ,NBERST03 ,NBOTPAOB ,NBPAST01 ,
     &            NBSSSTTR ,NBSSSTTI
      USE YOMIOD   , ONLY : NOUT

#include "implic.h"

!*       0.             LAND SURFACE DATA
!                       -----------------

      IF(KBTYP.EQ.NBOTLSUR)               THEN
        KOBTYP = NSYNOP

!*          0.1         (0,3)    - AUTOMATIC LAND SYNOP

        IF(KBSUBT.EQ.NBLSSTAS)              THEN
          KCDTYP = NATSCD

!*          0.2         (0,4)    - AUTOMATIC LAND SYNOP (HIGH)

        ELSEIF(KBSUBT.EQ.NBLSSTH3)         THEN
          KCDTYP = NATSCD

!*          0.3         (0,1)    - SYNOP

        ELSEIF(KBSUBT.EQ.NBLSSTSY)         THEN
          KCDTYP = NSRSCD

!*          0.4         (0,2)    - SYNOP

        ELSEIF(KBSUBT.EQ.NBLSSTH1)         THEN
          KCDTYP = NSRSCD

!*          0.5         (0,9)    - ABBREVIATED SYNOP

        ELSEIF(KBSUBT.EQ.NBLSSTSA)         THEN
          KCDTYP = NSRSCD

!*          0.6         (0,10)   - ABBREVIATED SYNOP

        ELSEIF(KBSUBT.EQ.NBLSSTH2)         THEN
          KCDTYP = NSRSCD

!*          0.7                  - NOT KNOWN BUFR SUBTYPE

        ELSE
          WRITE(NOUT,'(''0ERROR IN SUBROUTINE BUF2CMAT'')')
          WRITE(NOUT,'('' UNKNOWN BUFR SUBTYPE'')')
          WRITE(NOUT,'('' BUFR TYPE    = '',I10)') KBTYP
          WRITE(NOUT,'('' BUFR SUBTYPE = '',I10)') KBSUBT
          CALL ENDRUN
        ENDIF
!*
!-----------------------------------------------------------------------

!*       1.             SEA SURFACE DATA
!                       ----------------

      ELSEIF(KBTYP.EQ.NBOTSSUR)            THEN

!*          1.1         (1,21)   - DRIBU 1

        IF(KBSUBT.EQ.NBSSSTD1)             THEN
          KOBTYP = NDRIBU
          KCDTYP = NDRBCD

!*          1.2         (1,13)   - AUTOMATIC SHIP

        ELSEIF(KBSUBT.EQ.NBSSSTAS)        THEN
          KOBTYP = NSYNOP
          KCDTYP = NATSHS

!*          1.3         (1,19)   - REDUCED SHIP

        ELSEIF(KBSUBT.EQ.NBSSSTRS)        THEN
          KOBTYP = NSYNOP
          KCDTYP = NSHRED

!*          1.4         (1,11)   - SHIP 1

        ELSEIF(KBSUBT.EQ.NBSSSTS1)        THEN
          KOBTYP = NSYNOP
          KCDTYP = NSHSCD

!*          1.5         (1, 9)   - SHIP 2

        ELSEIF(KBSUBT.EQ.NBSSSTS2)        THEN
          KOBTYP = NSYNOP
          KCDTYP = NSHSCD

!*          1.6         (1,22)   - SHIP 3 (BATHY)

        ELSEIF(KBSUBT.EQ.NBSSSTD2)        THEN
          KOBTYP = NDRIBU
          KCDTYP = NBATHY

!*          1.7         (1,23)   - SHIP 4 (TESAC)

        ELSEIF(KBSUBT.EQ.NBSSSTD3)        THEN
          KOBTYP = NDRIBU
          KCDTYP = NTESAC

!*          1.8                  - NOT KNOWN BUFR SUBTYPE

        ELSE  
          WRITE(NOUT,'(''0ERROR IN SUBROUTINE BUF2CMAT'')')
          WRITE(NOUT,'('' UNKNOWN BUFR SUBTYPE'')')
          WRITE(NOUT,'('' BUFR TYPE    = '',I10)') KBTYP
          WRITE(NOUT,'('' BUFR SUBTYPE = '',I10)') KBSUBT
          CALL ENDRUN
        ENDIF
!*
!-----------------------------------------------------------------------

!*       2.             UPPER AIR SOUNDINGS
!                       -------------------

      ELSEIF(KBTYP.EQ.NBOTUPAS)            THEN

!*          2.1         (2,91)   - PILOT

        IF(KBSUBT.EQ.NBUSSTPI)             THEN
          KOBTYP = NPILOT
          KCDTYP = NLDPCD

!*          2.2         (2,92)   - SHIP PILOT

        ELSEIF(KBSUBT.EQ.NBUSSTPS)        THEN
          KOBTYP = NPILOT
          KCDTYP = NSHPCD

!*          2.3         (2, 95)   - WIND PROFILERS

        ELSEIF(KBSUBT.EQ.NBUSSTWP)        THEN
          KOBTYP = NPILOT
          KCDTYP = NWPPCD

!*          2.4         (2,102)   - SHIP TEMP

        ELSEIF(KBSUBT.EQ.NBUSSTTS)        THEN
          KOBTYP = NTEMP
          KCDTYP = NSHTCD

!*          2.5         (2,103)   - TEMP DROP SONDE

        ELSEIF(KBSUBT.EQ.NBUSSTTD)        THEN
          KOBTYP = NTEMP
          KCDTYP = NTDROP

!*          2.6         (2,106)   - MOBILE TEMP

        ELSEIF(KBSUBT.EQ.NBUSSTTM)        THEN
          KOBTYP = NTEMP
          KCDTYP = NMBTMP

!*          2.7         (2,101)   - TEMP

        ELSEIF(KBSUBT.EQ.NBUSSTTE)        THEN
          KOBTYP = NTEMP
          KCDTYP = NLDTCD

!*          2.8         (2,104)   - ROCOB TEMP

        ELSEIF(KBSUBT.EQ.NBUSSTTR)        THEN
          KOBTYP = NTEMP
          KCDTYP = NROCOB

!*          2.9         (2,105)   - SHIP ROCOB TEMP

        ELSEIF(KBSUBT.EQ.NBUSSTRS)        THEN
          KOBTYP = NTEMP
          KCDTYP = NROCSH

!*          2.10                  - NOT KNOWN BUFR SUBTYPE

        ELSE  
          WRITE(NOUT,'(''0ERROR IN SUBROUTINE BUF2CMAT'')')
          WRITE(NOUT,'('' UNKNOWN BUFR SUBTYPE'')')
          WRITE(NOUT,'('' BUFR TYPE    = '',I10)') KBTYP
          WRITE(NOUT,'('' BUFR SUBTYPE = '',I10)') KBSUBT
          CALL ENDRUN
        ENDIF
!*
!-----------------------------------------------------------------------

!        3.             SATELLITE SOUNDINGS
!                       -------------------

      ELSEIF(KBTYP.EQ.NBOTSATS)            THEN

!*          3.1         (3,0)    - HIGH RESOLUTION TOVS

        IF(KBSUBT.EQ.NBSSTHT1)             THEN
          KOBTYP = NSATEM
          KCDTYP = NGTHR2

!*          3.2         (3,51)   - HIGH RESOLUTION TOVS

        ELSEIF(KBSUBT.EQ.NBSSTHT2)        THEN
          KOBTYP = NSATEM
          KCDTYP = NGTHR2

!*          3.2.1       (3,53)   - HIGH RESOLUTION TOVS (RTOVS)

        ELSEIF(KBSUBT.EQ.NBSSTHT3)        THEN
          KOBTYP = NSATEM
          KCDTYP = NGTHR1

!*          3.2.2       (3,54)   - LEVEL-1C RADIANCE DATA:
!                                  TOVB:
!                                  1. HIRS,MSU,SSU (NOAA14)
!                                  2. HIRS,MSU     (NOAA11)

        ELSEIF(KBSUBT.EQ.NBSSTHT4)        THEN
          KOBTYP = NSATEM
          KCDTYP = NGTHRB

!*          3.2.3       (3,55)   - LEVEL-1C RADIANCE DATA:
!                                  ATOV:
!                                  1. HIRS,AMSU-A,AMSU-B (NOAA15)

        ELSEIF(KBSUBT.EQ.NBSSTHT5)        THEN
          KOBTYP = NSATEM
          KCDTYP = NGTHRB

!*          3.2.4       (3,129)  - TRMM

        ELSEIF(KBSUBT.EQ.NBSSSTTR)        THEN
          KOBTYP = NSATEM
          KCDTYP = NSSMI

!*          3.2.5       (3,130)  - TMI

        ELSEIF(KBSUBT.EQ.NBSSSTTI)        THEN
          KOBTYP = NSATEM
          WRITE(NOUT,'(''0ERROR IN SUBROUTINE BUF2CMAT'')')
          WRITE(NOUT,'('' UNKNOWN CMA CODE TYPE'')')
          WRITE(NOUT,'('' BUFR TYPE    = '',I10)') KBTYP
          WRITE(NOUT,'('' BUFR SUBTYPE = '',I10)') KBSUBT
          CALL ENDRUN

!*          3.3         (3,161)  - PAOB

        ELSEIF(KBSUBT.EQ.NBSSTPAO)        THEN
          KOBTYP = NPAOB
          KCDTYP = NPABCD

!*          3.4         (3,61)   - SATEM, LOW LEVEL TEMPERATURES

        ELSEIF(KBSUBT.EQ.NBSSTSLT)        THEN
          KOBTYP = NSATEM
          KCDTYP = NSTMCD

!*          3.5         (3,62)   - SATEM, PWC

        ELSEIF(KBSUBT.EQ.NBSSTSPW)        THEN
          KOBTYP = NSATEM
          KCDTYP = NSTMCD

!*          3.6         (3,63)   - SATEM, HIGH LEVEL TEMPERATURES

        ELSEIF(KBSUBT.EQ.NBSSTSHT)       THEN
          KOBTYP = NSATEM
          KCDTYP = NSTMCD

!*          3.7         (3,65)   - MERGED SATEM

        ELSEIF(KBSUBT.EQ.NBSSTSME)       THEN
          KOBTYP = NSATEM
          KCDTYP = NSTMCD

!*          3.8         (3,71)   - 250KM TOVS, LOW LEVEL TEMPERATURES

        ELSEIF(KBSUBT.EQ.NBSSTTLT)       THEN
          KOBTYP = NSATEM
          KCDTYP = NSTOVS

!*          3.9         (3,72)   - 250KM TOVS, PWC

        ELSEIF(KBSUBT.EQ.NBSSTTPW)       THEN
          KOBTYP = NSATEM
          KCDTYP = NSTOVS

!*          3.10        (3,73)   - 250KM TOVS, HIGH LEVEL TEMPERATURES

        ELSEIF(KBSUBT.EQ.NBSSTTHT)       THEN
          KOBTYP = NSATEM
          KCDTYP = NSTOVS

!*          3.11        (3,75)   - MERGED 250KM TOVS

        ELSEIF(KBSUBT.EQ.NBSSTTME)       THEN
          KOBTYP = NSATEM
          KCDTYP = NSTOVS

!*          3.12                 - NOT KNOWN BUFR SUBTYPE

        ELSE  
          WRITE(NOUT,'(''0ERROR IN SUBROUTINE BUF2CMAT'')')
          WRITE(NOUT,'('' UNKNOWN BUFR SUBTYPE'')')
          WRITE(NOUT,'('' BUFR TYPE    = '',I10)') KBTYP
          WRITE(NOUT,'('' BUFR SUBTYPE = '',I10)') KBSUBT
          CALL ENDRUN
        ENDIF
!*
!-----------------------------------------------------------------------

!        4.             AIREPS
!                       ------

      ELSEIF(KBTYP.EQ.NBOTAIRE)            THEN
        KOBTYP = NAIREP

!*          4.1         (4,142)  - AIREP

        IF(KBSUBT.EQ.NBAISTAI)             THEN
          KCDTYP = NAIRCD

!*          4.2         (4,143)  - COLBA

        ELSEIF(KBSUBT.EQ.NBAISTCO)        THEN
          KCDTYP = NCOLBA


!*          4.3         (4,144)  - AMDAR
        ELSEIF(KBSUBT.EQ.NBAISTAM)        THEN
          KCDTYP = NAMDAR

!*          4.4         (4,145)  - ACAR

        ELSEIF(KBSUBT.EQ.NBAISTAC)        THEN
          KCDTYP = NACARS

!*          4.5                  - NOT KNOWN BUFR SUBTYPE

        ELSE  
          WRITE(NOUT,'(''0ERROR IN SUBROUTINE BUF2CMAT'')')
          WRITE(NOUT,'('' UNKNOWN BUFR SUBTYPE'')')
          WRITE(NOUT,'('' BUFR TYPE    = '',I10)') KBTYP
          WRITE(NOUT,'('' BUFR SUBTYPE = '',I10)') KBSUBT
          CALL ENDRUN
        ENDIF
!*
!-----------------------------------------------------------------------

!        5.             SATOBS
!                       ------

      ELSEIF(KBTYP.EQ.NBOTSATO)            THEN
        KOBTYP = NSATOB

!*          5.1         (5,82)   - TEMPERATURE+WIND SATOBS

        IF(KBSUBT.EQ.NBSOSTTW)             THEN
          KCDTYP = NSTBCD

!*          5.2         (5,83)   - WIND ONLY SATOBS

        ELSEIF(KBSUBT.EQ.NBSOSTWO)        THEN
          KCDTYP = NSTBCD

!*          5.3         (5,84)   - TEMPERATURE ONLY SATOB 1

        ELSEIF(KBSUBT.EQ.NBSOSTT1)        THEN
          KCDTYP = NSTBCD

!*          5.4         (5,85)   - TEMPERATURE ONLY SATOB 2

        ELSEIF(KBSUBT.EQ.NBSOSTT2)        THEN
          KCDTYP = NSTBCD

!*          5.5         (5,86)   - HIGH RESOLUTION VIS WIND SATOB

        ELSEIF(KBSUBT.EQ.NBSOST86)        THEN
          KCDTYP = NSTB86

!*          5.6         (5,87)   - AMV SATOB

        ELSE IF(KBSUBT.EQ.NBSOST87)       THEN
          KCDTYP = NSTB87

!*          5.7                  - NOT KNOWN BUFR SUBTYPE

        ELSE  
          WRITE(NOUT,'(''0ERROR IN SUBROUTINE BUF2CMAT'')')
          WRITE(NOUT,'('' UNKNOWN BUFR SUBTYPE'')')
          WRITE(NOUT,'('' BUFR TYPE    = '',I10)') KBTYP
          WRITE(NOUT,'('' BUFR SUBTYPE = '',I10)') KBSUBT
          CALL ENDRUN
        ENDIF
!*
!-----------------------------------------------------------------------

!        6.             ERS-1/SSMI
!                       ----------

      ELSEIF(KBTYP.EQ.NBOTERS1)            THEN
        KOBTYP = NSCATT
        IF(KBSUBT.EQ.NBERST03)               THEN
          KOBTYP = NSATEM
        ENDIF

!*          6.1         (12,8)   - ERS-1
!                       (12,122)
        IF(KBSUBT.EQ.NBERST01)             THEN
          KCDTYP = NSCAT1

!*          6.2         (12,122) - ERS-1

        ELSEIF(KBSUBT.EQ.NBERST02)        THEN
          KCDTYP = NSCAT2

!*          6.3         (12,127) - SSMI

        ELSEIF(KBSUBT.EQ.NBERST03)        THEN
          KCDTYP = NSSMI

!*          6.5                  - NOT KNOWN BUFR SUBTYPE

        ELSE  
          WRITE(NOUT,'(''0ERROR IN SUBROUTINE BUF2CMAT'')')
          WRITE(NOUT,'('' UNKNOWN BUFR SUBTYPE'')')
          WRITE(NOUT,'('' BUFR TYPE    = '',I10)') KBTYP
          WRITE(NOUT,'('' BUFR SUBTYPE = '',I10)') KBSUBT
          CALL ENDRUN
        ENDIF
!*
!-----------------------------------------------------------------------

!*       7.             PAOB
!                       ----

      ELSEIF(KBTYP.EQ.NBOTPAOB)            THEN
        KOBTYP = NPAOB

!*          7.1         (253,164) - PAOB

        IF(KBSUBT.EQ.NBPAST01)             THEN
          KCDTYP = NPABCD

!*          7.2                  - NOT KNOWN BUFR SUBTYPE

        ELSE  
          WRITE(NOUT,'(''0ERROR IN SUBROUTINE BUF2CMAT'')')
          WRITE(NOUT,'('' UNKNOWN BUFR SUBTYPE'')')
          WRITE(NOUT,'('' BUFR TYPE    = '',I10)') KBTYP
          WRITE(NOUT,'('' BUFR SUBTYPE = '',I10)') KBSUBT
          CALL ENDRUN
        ENDIF
!*
!-----------------------------------------------------------------------

!        9.             ERROR HANDLING
!                       --------------

      ELSE

!*          9.1         UNKNOWN BUFR TYPE AND SUBTYPE

        WRITE(NOUT,'(''0ERROR IN SUBROUTINE BUF2CMAT'')')
        WRITE(NOUT,'('' UNKNOWN BUFR TYPE OR SUBTYPE'')')
        WRITE(NOUT,'('' BUFR TYPE    = '',I10)') KBTYP
        WRITE(NOUT,'('' BUFR SUBTYPE = '',I10)') KBSUBT
        CALL ENDRUN
      ENDIF
!*
!-----------------------------------------------------------------------

!        10.            RETURN
!                       ------

      RETURN
      END SUBROUTINE BUF2CMAT
