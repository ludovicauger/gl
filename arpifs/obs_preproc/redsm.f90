      SUBROUTINE REDSM

!**** SUBROUTINE REDSM - FIND SYNOP MASS OBSERVATIONS REDUNDANT TO TEMP

!          HEIKKI JARVINEN   ECMWF          31/DEC/1996

!*    PURPOSE
!     -------

!        FIND SYNOP MASS OBSERVATIONS REDUNDANT TO TEMP

!**   INTERFACE
!     ---------

!        CALL REDSM

!        REDSM IS CALLED BY SUBROUTINE REDUN

!*    METHOD
!     ------

!        LOOP OVER THE GLOBAL ARRAYS OF SYNOPTIC REPORTS AND FIND THE
!     TEMP-SYNOP PAIRS WHERE THE TEMP REPORT IS OWNED BY ANYONE A COPY
!     IS IN RDISTR-FILE), AND THE SYNOP REPORT IS AT THE LOCAL
!     PROCESSOR. ALL THIS IS DUE TO THE FACT THAT WE CANNOT RELY ON
!     HAVING ALL THE REPORTS FROM THE SAME STATION ON SAME PROCESSOR
!     (ESPECIALLY IN 4D-VAR WHERE THE SCREENING IS DONE IN 3D-VAR MANNER.

!     REFERENCE REPORT A TEMP:

!     * SYNOP REPORT:
!       - MASS OBSERVATION IS REDUNDANT FOR TEMP MASS OBSERVATION,
!         IF TEMP DATUM BELOW (SYNOP DATUM PRESSURE - 50hPa)

!*    EXTERNALS
!     ---------

!        GERSTA - GET REPORT STATUS
!        CHRSTA - CHANGE REPORT STATUS
!        CHREVE - CHANGE REPORT EVENT
!        STORD  - STORE DATUM POINTERS INTO LEVEL TABLES
!        REFTIM - GET REFERENCE TIME

!**   MODIFICATIONS
!     -------------

!     ------------------------------------------------------------------


      USE YOMOBA   , ONLY : ROBSAR
      USE YOMCMHDR , ONLY : NCMRLN   ,NCMDAT   ,NCMETM
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCOCTP , ONLY : NSYNOP   ,NTEMP
      USE YOMANA   , ONLY : NANDAT   ,NANTIM
      USE YOMANCS  , ONLY : RDEGREES
      USE YOMSCC   , ONLY : LSCDPR
      USE YOMSCREE , ONLY : NGLSYN   ,RGLSYN   ,RDISTR
      USE YOMMP    , ONLY : NPRCIDS  ,MYPROC

      IMPLICIT LOGICAL(L)


      INTEGER IRSTA(4),JSTA(NGLSYN),JEND(NGLSYN)
      CHARACTER (LEN=8) CLRFID
      CHARACTER (LEN=5) CLRFTYP,CLOBTYP

#include "fcobs.h"
!*
!     ------------------------------------------------------------------

!        1.       PRECALCULATE POINTERS TO STATION SEQUENCES
!                 ------------------------------------------
!*
!           1.0   INITIALIZE

      INSQ = 0
      ISTA = 1
      IEND = 1
      IF( NGLSYN.GE.1 )THEN
        ST = RGLSYN(10,1)
      ENDIF
!*
!           1.1   LOOP OVER THE GLOBAL "SYNOPTIC" ARRAY
!                 - RGLSYN SORTED WITH STATION ID IN A UNIQUE WAY

      DO JOBS = 2, NGLSYN

!*          1.2   SEARCH FOR A SEQUENCE OF MORE THAN 2 SAME STATION IDS
!                 AND COMPOSE THE INITIAL ENTRIES FOR DISTRIBUTION

        IF(RGLSYN(10,JOBS).EQ.ST) THEN
          IEND = JOBS
        ELSE
          IF(IEND.GT.ISTA) THEN
            INSQ = INSQ + 1
            JSTA(INSQ) = ISTA
            JEND(INSQ) = IEND
          ENDIF
          ST = RGLSYN(10,JOBS)
          ISTA = JOBS
          IEND = JOBS
        ENDIF
      ENDDO
      IF(IEND.GT.ISTA) THEN
        INSQ = INSQ + 1
        JSTA(INSQ) = ISTA
        JEND(INSQ) = IEND
      ENDIF
!*
!     ------------------------------------------------------------------

!        2.       STUDY ALL THE SEQUENCES
!                 -----------------------
!*
!           2.1   START THE LOOP OVER THE SEQUENCES

      SEQUENCE_LOOP: DO JSEQ = 1, INSQ
!*
!           2.2   START THE LOOP OVER THE SEQUENCES

        OUTER_LOOP: DO JREF = JSTA(JSEQ), JEND(JSEQ)

!*          2.3   OBSERVATION TYPE: ONLY TEMP ALLOWED

          IRFTYP = INTREA(RGLSYN( 6,JREF))
          IF(IRFTYP.NE.NTEMP) CYCLE OUTER_LOOP
!*
!           2.4   COLLECT HEADER INFORMATION OF REFERENCE REPORT

          IOWNTE = INTREA(RGLSYN( 1,JREF))
          ZRFLAT = RGLSYN( 4,JREF)
          ZRFLON = RGLSYN( 5,JREF)
          ZIDREF = RGLSYN(10,JREF)
!*
!           2.5   START THE INNER LOOP

          INNER_LOOP: DO JOBS = JSTA(JSEQ), JEND(JSEQ)

!*          2.6   EXCLUDE INCEST

            IF(JOBS.EQ.JREF) CYCLE INNER_LOOP

!*          2.7   OBSERVATION TYPE

            IOBTYP = INTREA(RGLSYN( 6,JOBS))
            IF(IOBTYP.NE.NSYNOP) CYCLE INNER_LOOP

!*          2.8   CHECK WHETHER REPORT STILL ACTIVE
!                 - cannot be checked as different processors
!                   have done different decisions. Just do it
!                   for all synop reports!

!*          2.9   I HAVE TO BE THE OWNER OF THE SYNOP REPORT

            IOWNSY = INTREA(RGLSYN( 1,JOBS))
            IF(IOWNSY.NE.NPRCIDS(MYPROC)) CYCLE INNER_LOOP

!           2.10  LATITUDE, LONGITUDE

            ZOBLAT = RGLSYN( 4,JOBS)
            IF(ZRFLAT.NE.ZOBLAT) CYCLE INNER_LOOP
            ZOBLON = RGLSYN( 5,JOBS)
            IF(ZRFLON.NE.ZOBLON) CYCLE INNER_LOOP
!*
!           2.11  STATION ID

            ZIDOBS = RGLSYN(10,JOBS)
            IF(ZIDREF.NE.ZIDOBS) CYCLE INNER_LOOP
!*
!     ------------------------------------------------------------------

!        3.       COMPARE OBSERVATIONS
!                 --------------------

!*          3.0   INITIALIZE POINTERS TO SYNOP REPORT

            ISYNPO = INTREA(RGLSYN( 2,JOBS))
            ISYNLN = INTREA(ROBSAR(ISYNPO+NCMRLN))

!*          3.1   INITIALIZE POINTERS TO TEMP  REPORT

            IF(IOWNTE.EQ.NPRCIDS(MYPROC)) THEN
              ITEMPO = INTREA(RGLSYN( 2,JREF))
              ITEMLN = INTREA(ROBSAR(ITEMPO+NCMRLN))
              CALL REDTS(ROBSAR(ITEMPO+1),ITEMLN
     &         ,ROBSAR(ISYNPO+1),ISYNLN)
            ELSE
              ITEMPO = INTREA(RGLSYN(15,JREF))
              ITEMLN = INTREA(RDISTR(ITEMPO+NCMRLN))
              CALL REDTS(RDISTR(ITEMPO+1),ITEMLN
     &         ,ROBSAR(ISYNPO+1),ISYNLN)
            ENDIF

!*          3.2   INFORM

            IF(LSCDPR) THEN
              CLRFTYP = ' TEMP'
              CLOBTYP = 'SYNOP'
              IF(IOWNTE.EQ.MYPROC) THEN
                ITEMPO = INTREA(RGLSYN( 2,JREF))
                IRFDAT = INTREA(ROBSAR(ITEMPO+NCMDAT))
                IRFETM = INTREA(ROBSAR(ITEMPO+NCMETM))
              ELSE
                ITEMPO = INTREA(RGLSYN(15,JREF))
                IRFDAT = INTREA(RDISTR(ITEMPO+NCMDAT))
                IRFETM = INTREA(RDISTR(ITEMPO+NCMETM))
              ENDIF
              IOBDAT = INTREA(RGLSYN( 8,JOBS))
              IOBETM = INTREA(RGLSYN( 9,JOBS))
              CALL REFTIM(IRFDAT,IRFETM,IRF)
              CALL REFTIM(IOBDAT,IOBETM,ICU)
              CALL REFTIM(NANDAT,NANTIM,IAN)
              WRITE(NULOUT,'('' REDUNDANT(2) '',A5,''/'',A5,
     &         '' AT '',2(F7.2,1X),
     &         '' AN-TIME '',I8,1X,I6,'' REF: DT '',I4,
     &         '' OBS: DT '',I4)')
     &         CLRFTYP,CLOBTYP,ZOBLAT*RDEGREES,
     &         ZOBLON*RDEGREES,NANDAT,NANTIM,(IRF-IAN),(ICU-IAN)
            ENDIF

!     ------------------------------------------------------------------

!        4.       CLOSE THE LOOP OVER ...
!                 -----------------------

!*          4.1   ... THE OBSERVATIONS

          ENDDO INNER_LOOP

!*          4.2   ... THE OBSERVATIONS

        ENDDO OUTER_LOOP

!*          4.3   ... THE SEQUENCES

      ENDDO SEQUENCE_LOOP
!*
!     ------------------------------------------------------------------

!        5.       RETURN
!                 ------
      RETURN
      END SUBROUTINE REDSM
