      SUBROUTINE CMA2BUFT(KOBTYP,KCDTYP,KBTYP,KBSUBT)

!**** SUBROUTINE CMA2BUFT - CONVERT CMA OBS. AND CODE TYPE TO BUFR
!                           TYPE AND SUBTYPE

!        D. VASILJEVIC   ECMWF     21/9/94

!     PURPOSE
!     -------

!        CONVERT CMA OBS. AND CODE TYPE TO BUFR TYPE AND SUBTYPE

!**   INTERFACE
!     ---------

!        CALL CMA2BUFT(KOBTYP,KCDTYP,KBTYP,KBSUBT)

!     WHERE:
!           KOBTYP = INPUT CMA OBS. TYPE
!           KCDTYP = INPUT CMA CODE TYPE
!           KBTYP  = OUTPUT BUFR TYPE
!           KBSUBT = OUTPUT BUFR SUBTYPE

!        CMA2BUFT IS CALLED BY SUBROUTINES:

!     METHOD
!     ------

!        IF THE INPUT CMA OBS. AND CODE TYPE ARE CONVERTED INTO BUFR
!     TYPE AND SUBTYPE.

!     EXTERNALS
!     ---------

!        ENDRUN - ERROR EXIT ROUTINE

!-----------------------------------------------------------------------


      USE YOMCOCTP , ONLY : NSYNOP   ,NSRSCD   ,NATSCD   ,NSHSCD   ,
     &            NSHRED   ,NATSHS   ,NAIREP   ,NAIRCD   ,NCOLBA   ,
     &            NAMDAR   ,NACARS   ,NSATOB   ,NSTBCD   ,NSTB86   ,
     &            NSTB87   ,
     &            NDRIBU   ,NDRBCD   ,NBATHY   ,NTESAC   ,NTEMP    ,
     &            NLDTCD   ,NSHTCD   ,NTDROP   ,NMBTMP   ,NPILOT   ,
     &            NLDPCD   ,NSHPCD   ,NWPPCD   ,NSATEM   ,NSTMCD   ,
     &            NSTOVS   ,NGTHRB   ,NGTHR1   ,NGTHR2   ,NSSMI    ,
     &            NPAOB    ,NPABCD   ,NSCATT   ,NSCAT1   ,NSCAT2   ,
     &            NRARAD   ,NROCOB   ,NROCSH   ,NSYRCD
      USE YOMBOCTP , ONLY : NBOTLSUR ,NBLSSTSY ,NBLSSTAS ,NBOTSSUR ,
     &            NBSSSTD1 ,NBSSSTAS ,NBSSSTRS ,NBSSSTS1 ,NBSSSTD2 ,
     &            NBSSSTD3 ,NBOTUPAS ,NBUSSTPI ,NBUSSTPS ,NBUSSTWP ,
     &            NBUSSTTS ,NBUSSTTD ,NBUSSTTM ,NBUSSTTE ,NBOTSATS ,
     &            NBSSTHT2 ,NBSSTHT3 ,NBSSTHT4 ,NBSSTSME ,NBSSTTME ,
     &            NBOTAIRE ,NBAISTAI ,NBAISTCO ,NBAISTAM ,NBAISTAC ,
     &            NBOTSATO ,NBSOSTTW ,NBSOST86 ,NBSOST87 ,NBOTERS1 ,
     &            NBERST01 ,NBERST02 ,NBERST03 ,NBOTPAOB ,NBPAST01 ,
     &            NBSSTHT5 ,NBUSSTTR ,NBUSSTRS ,NBSSSTTR ,NBSSSTTI
      USE YOMIOD   , ONLY : NOUT

#include "implic.h"

!*                      SYNOP
!                       -----

      IF(KOBTYP.EQ.NSYNOP  )               THEN
        KBTYP  = NBOTLSUR

!*          1.1         (0,3)    - AUTOMATIC LAND SYNOP

        IF(KCDTYP.EQ.NATSCD  )               THEN
          KBSUBT = NBLSSTAS

!*          1.2         (0,1)    - LAND SYNOP

        ELSEIF(KCDTYP.EQ.NSRSCD  )          THEN
          KBSUBT = NBLSSTSY

!*          1.3         (1,13)   - AUTOMATIC SHIP

        ELSEIF(KCDTYP.EQ.NATSHS  )         THEN
          KBTYP  = NBOTSSUR
          KBSUBT = NBSSSTAS

!*          1.4         (1,19)   - REDUCED SHIP

        ELSEIF(KCDTYP.EQ.NSHRED  )         THEN
          KBTYP  = NBOTSSUR
          KBSUBT = NBSSSTRS

!*          1.5         (1,11)   - SHIP 1

        ELSEIF(KCDTYP.EQ.NSHSCD  )         THEN
          KBTYP  = NBOTSSUR
          KBSUBT = NBSSSTS1

!*          1.5         (1,15)   - FRENCH SYNOP AUTOMATIC LAND REPORT

        ELSEIF(KCDTYP.EQ.NSYRCD  )         THEN
          WRITE(NOUT,'(''0ERROR IN SUBROUTINE CMA2BUFT'')')
          WRITE(NOUT,'('' UNKNOWN BUFR SUBTYPE FOR FRENCH SYNOP'',
     &                 '' AUTOMATIC LAND REPORT'')')
          WRITE(NOUT,'('' CMA TYPE     = '',I10)') KOBTYP
          WRITE(NOUT,'('' CMA CODE TYPE= '',I10)') KCDTYP
          CALL ENDRUN

!*          1.6                  - NOT KNOWN CMA CODE TYPE

        ELSE
          WRITE(NOUT,'(''0ERROR IN SUBROUTINE CMA2BUFT'')')
          WRITE(NOUT,'('' UNKNOWN BUFR SUBTYPE'')')
          WRITE(NOUT,'('' CMA TYPE     = '',I10)') KOBTYP
          WRITE(NOUT,'('' CMA CODE TYPE= '',I10)') KCDTYP
          CALL ENDRUN
        ENDIF
!*
!-----------------------------------------------------------------------

!        2.             AIREP
!                       -----

      ELSEIF(KOBTYP.EQ.NAIREP  )            THEN
        KBTYP  = NBOTAIRE

!*          2.1         (4,142)  - AIREP

        IF(KCDTYP.EQ.NAIRCD  )                 THEN
          KBSUBT = NBAISTAI

!*          2.2         (4,143)  - COLBA

        ELSEIF(KCDTYP.EQ.NCOLBA  )            THEN
          KBSUBT = NBAISTCO

!*          2.3         (4,144)  - AMDAR

        ELSEIF(KCDTYP.EQ.NAMDAR  )            THEN
          KBSUBT = NBAISTAM

!*          2.4         (4,145)  - ACAR

        ELSEIF(KCDTYP.EQ.NACARS  )            THEN
          KBSUBT = NBAISTAC

!*          2.5                  - NOT CMA BUFR CODE TYPE

        ELSE  
          WRITE(NOUT,'(''0ERROR IN SUBROUTINE CMA2BUFT'')')
          WRITE(NOUT,'('' UNKNOWN CMA CODE TYPE'')')
          WRITE(NOUT,'('' CMA TYPE     = '',I10)') KOBTYP
          WRITE(NOUT,'('' CMA CODE TYPE= '',I10)') KCDTYP
          CALL ENDRUN
        ENDIF
!*
!-----------------------------------------------------------------------

!        3.             SATOB
!                       -----

      ELSEIF(KOBTYP.EQ.NSATOB  )            THEN
        KBTYP = NBOTSATO

!*          3.1         (5,82)   - TEMPERATURE+WIND SATOBS

        IF(KCDTYP.EQ.NSTBCD  )                 THEN
          KBSUBT = NBSOSTTW

!*          3.2         (5,86)   - HIGH RES. VIS WIND SATOBS

        ELSEIF(KCDTYP.EQ.NSTB86  )                 THEN
          KBSUBT = NBSOST86

!*          3.3         (5,87)   - AMV WIND SATOBS

        ELSEIF(KCDTYP.EQ.NSTB87  )                 THEN
          KBSUBT = NBSOST87

!*          3.4                  - NOT KNOWN CMA CODE TYPE

        ELSE  
          WRITE(NOUT,'(''0ERROR IN SUBROUTINE CMA2BUFT'')')
          WRITE(NOUT,'('' UNKNOWN CMA CODE TYPE'')')
          WRITE(NOUT,'('' CMA TYPE     = '',I10)') KOBTYP
          WRITE(NOUT,'('' CMA CODE TYPE= '',I10)') KCDTYP
          CALL ENDRUN
        ENDIF
!*
!-----------------------------------------------------------------------

!        4.             DRIBU
!                       -----

      ELSEIF(KOBTYP.EQ.NDRIBU  )            THEN
        KBTYP = NBOTSSUR

!*          4.1         (1,21)   - DRIBU 1

        IF(KCDTYP.EQ.NDRBCD  )                 THEN
          KBSUBT = NBSSSTD1

!*          4.2         (1,22)   - SHIP 3 (BATHY)

        ELSEIF(KCDTYP.EQ.NBATHY  )            THEN
          KBSUBT = NBSSSTD2

!*          4.3         (1,23)   - SHIP 4 (TESAC)

        ELSEIF(KCDTYP.EQ.NTESAC  )            THEN
          KBSUBT = NBSSSTD3

!*          4.4                  - NOT KNOWN CMA CODE TYPE

        ELSE  
          WRITE(NOUT,'(''0ERROR IN SUBROUTINE CMA2BUFT'')')
          WRITE(NOUT,'('' UNKNOWN CMA CODE TYPE'')')
          WRITE(NOUT,'('' CMA TYPE     = '',I10)') KOBTYP
          WRITE(NOUT,'('' CMA CODE TYPE= '',I10)') KCDTYP
          CALL ENDRUN
        ENDIF
!*
!-----------------------------------------------------------------------

!        5.             TEMP
!                       ----

      ELSEIF(KOBTYP.EQ.NTEMP   )            THEN
        KBTYP = NBOTUPAS

!*          5.1         (2,102)   - SHIP TEMP

        IF(KCDTYP.EQ.NSHTCD  )                 THEN
          KBSUBT = NBUSSTTS

!*          5.2         (2,103)   - TEMP DROP SONDE

        ELSEIF(KCDTYP.EQ.NTDROP  )            THEN
          KBSUBT = NBUSSTTD

!*          5.3         (2,106)   - MOBILE TEMP

        ELSEIF(KCDTYP.EQ.NMBTMP  )            THEN
          KBSUBT =  NBUSSTTM

!*          5.4         (2,101)   - TEMP

        ELSEIF(KCDTYP.EQ.NLDTCD  )            THEN
          KBSUBT = NBUSSTTE

!*          5.5         (2,104)   - ROCOB TEMP

        ELSEIF(KCDTYP.EQ.NROCOB  )            THEN
          KBSUBT = NBUSSTTR

!*          5.6         (2,105)   - SHIP ROCOB TEMP

        ELSEIF(KCDTYP.EQ.NROCSH  )            THEN
          KBSUBT = NBUSSTRS

!*          5.7                  - NOT KNOWN CMA CODE TYPE

        ELSE  
          WRITE(NOUT,'(''0ERROR IN SUBROUTINE CMA2BUFT'')')
          WRITE(NOUT,'('' UNKNOWN CMA CODE TYPE'')')
          WRITE(NOUT,'('' CMA TYPE     = '',I10)') KOBTYP
          WRITE(NOUT,'('' CMA CODE TYPE= '',I10)') KCDTYP
          CALL ENDRUN
        ENDIF
!*
!-----------------------------------------------------------------------

!        6.             PILOT
!                       -----

      ELSEIF(KOBTYP.EQ.NPILOT  )            THEN
        KBTYP = NBOTUPAS

!*          6.1         (2,91)   - PILOT

        IF(KCDTYP.EQ.NLDPCD  )                 THEN
          KBSUBT = NBUSSTPI

!*          6.2         (2,92)   - SHIP PILOT

        ELSEIF(KCDTYP.EQ.NSHPCD  )            THEN
          KBSUBT = NBUSSTPS

!*          6.3         (2, 95)   - WIND PROFILERS

        ELSEIF(KCDTYP.EQ.NWPPCD  )            THEN
          KBSUBT = NBUSSTWP

!*          6.4                  - NOT KNOWN CMA CODE TYPE

        ELSE  
          WRITE(NOUT,'(''0ERROR IN SUBROUTINE CMA2BUFT'')')
          WRITE(NOUT,'('' UNKNOWN CMA CODE TYPE'')')
          WRITE(NOUT,'('' CMA TYPE     = '',I10)') KOBTYP
          WRITE(NOUT,'('' CMA CODE TYPE= '',I10)') KCDTYP
          CALL ENDRUN
        ENDIF
!*
!-----------------------------------------------------------------------

!        7.             SATEM
!                       -----

      ELSEIF(KOBTYP.EQ.NSATEM  )            THEN
        KBTYP = NBOTSATS

!*          7.1         (3,0,51,53,54) - TOVS


!*          7.1.1       (3, 0)    - HIGH RESOLUTION TOVS


!*          7.1.2       (3,51)    - HIGH RESOLUTION TOVS

        IF(KCDTYP.EQ.NGTHR2  )                 THEN
          KBSUBT = NBSSTHT2

!*          7.1.3       (3,53)    - HIGH RESOLUTION TOVS (RTOVS)

        ELSEIF(KCDTYP.EQ.NGTHR1  )            THEN
          KBSUBT = NBSSTHT3

!*          7.1.4       (3,54,55) - LEVEL-1C RADIANCES:
!                                   TOVB:
!                                   1. HIRS,MSU,SSU        NOAA14
!                                   2. HIRS,MSU            NOAA11
!                                   ATOV:
!                                   1. HIRS,AMSU-A,AMSU-B  NOAA15

        ELSEIF(KCDTYP.EQ.NGTHRB  )            THEN
          KBSUBT = NBSSTHT4
!         KBSUBT = NBSSTHT5

!*          7.1.5       (3,129)   - TRMM (SAME AS SSMI)

          KBSUBT = NBSSSTTR

!*          7.1.6       (3,129)   - TMI (NOT DEFINED YET)


!*          7.2         (3,65)   - MERGED SATEM

        ELSEIF(KCDTYP.EQ.NSTMCD  )            THEN
          KBSUBT = NBSSTSME

!*          7.3         (3,75)   - MERGED 250KM TOVS

        ELSEIF(KCDTYP.EQ.NSTOVS  )            THEN
          KBSUBT = NBSSTTME

!*          7.4         (12,215) - SSMI
!                       ( 3,129) - TRMM

        ELSEIF(KCDTYP.EQ.NSSMI   )            THEN
          KBSUBT = NBERST03
          KBSUBT = NBSSSTTR

!*          7.5                  - NOT KNOWN CMA CODE TYPE

        ELSE  
          WRITE(NOUT,'(''0ERROR IN SUBROUTINE CMA2BUFT'')')
          WRITE(NOUT,'('' UNKNOWN CMA CODE TYPE'')')
          WRITE(NOUT,'('' CMA TYPE     = '',I10)') KOBTYP
          WRITE(NOUT,'('' CMA CODE TYPE= '',I10)') KCDTYP
          CALL ENDRUN
        ENDIF
!*
!-----------------------------------------------------------------------

!        8.             PAOB
!                       ----

      ELSEIF(KOBTYP.EQ.NPAOB   )            THEN
        KBTYP = NBOTPAOB

!*          8.1         (253,164) - PAOB

        IF(KCDTYP.EQ.NPABCD  )                 THEN
          KBSUBT = NBPAST01

!*          8.2                  - NOT KNOWN CMA CODE TYPE

        ELSE  
          WRITE(NOUT,'(''0ERROR IN SUBROUTINE CMA2BUFT'')')
          WRITE(NOUT,'('' UNKNOWN CMA CODE TYPE'')')
          WRITE(NOUT,'('' CMA TYPE     = '',I10)') KOBTYP
          WRITE(NOUT,'('' CMA CODE TYPE= '',I10)') KCDTYP
          CALL ENDRUN
        ENDIF
!*
!-----------------------------------------------------------------------

!        9.             SCAT
!                       ----

      ELSEIF(KOBTYP.EQ.NSCATT  )            THEN
        KBTYP = NBOTERS1

!*          9.1         (12,8)   - ERS-1

        IF(KCDTYP.EQ.NSCAT1  )                 THEN
          KBSUBT = NBERST01

!*          9.2         (12,122) - ERS-1

        ELSEIF(KCDTYP.EQ.NSCAT2  )            THEN
          KBSUBT = NBERST02

!*          9.3                  - NOT KNOWN CMA CODE TYPE

        ELSE  
          WRITE(NOUT,'(''0ERROR IN SUBROUTINE CMA2BUFT'')')
          WRITE(NOUT,'('' UNKNOWN CMA CODE TYPE'')')
          WRITE(NOUT,'('' CMA TYPE     = '',I10)') KOBTYP
          WRITE(NOUT,'('' CMA CODE TYPE= '',I10)') KCDTYP
          CALL ENDRUN
        ENDIF
!*
!-----------------------------------------------------------------------

!        10.            R. RADIANCE
!                       -----------

      ELSEIF(KOBTYP.EQ.NRARAD  )            THEN
!*
!-----------------------------------------------------------------------

!        11.            ERROR HANDLING
!                       --------------

      ELSE

!*          11.1        UNKNOWN CMA OBS. TYPE

        WRITE(NOUT,'(''0ERROR IN SUBROUTINE CMA2BUFT'')')
        WRITE(NOUT,'('' UNKNOWN CMA OBS. TYPE'')')
        WRITE(NOUT,'('' CMA TYPE     = '',I10)') KOBTYP
        WRITE(NOUT,'('' CMA CODE TYPE= '',I10)') KCDTYP
        CALL ENDRUN
      ENDIF
!*
!-----------------------------------------------------------------------

!        12.            RETURN
!                       ------

      RETURN
      END SUBROUTINE CMA2BUFT
